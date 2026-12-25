"""Exercise the real scheduler with local files and stand-ins for external tools."""

import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(
    shutil.which("snakemake") is None, reason="requires the Snakemake environment"
)


@pytest.fixture
def workflow(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(
        "PYTHONPATH", os.pathsep.join([str(ROOT), os.getenv("PYTHONPATH", "")])
    )
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    for name in (
        "r1",
        "r2",
        "contigs.fasta",
        "contigs.paths",
        "assembly_graph_after_simplification.gfa",
    ):
        Path(name).touch()
    Path("database").mkdir()
    Path("database/version.txt").write_text("1")
    Path("database/genomad_db").write_text("fixture")
    Path("reads").write_text("read1 read2\nr1 r2\n")
    Path("assembly").write_text("read1 read2 assembly_dir\nr1 r2 .\n")
    Path("contigs").write_text("read1 read2 contigs\nr1 r2 contigs.fasta\n")
    return Path("nested/run dir")


def run(*args, success=True):
    result = subprocess.run(
        [sys.executable, "-m", "PlasMAAG", *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    assert (result.returncode == 0) == success, result.stdout
    return result.stdout


def stub(name, body):
    path = Path(name)
    path.write_text(f"#!{sys.executable}\n" + body)
    path.chmod(0o755)


@pytest.mark.parametrize(
    "mode,table,assemble,graph",
    [
        ("-r", "reads", True, True),
        ("-a", "assembly", False, True),
        ("-c", "contigs", False, False),
    ],
)
def test_dryrun_modes(workflow, mode, table, assemble, graph):
    log = run(
        mode,
        table,
        "-o",
        workflow,
        "-t",
        "2",
        "-n",
        "-d",
        "database",
        "-s",
        "--printshellcmds --config min_contig_len=2500",
    )
    assert ("rule spades:" in log) == assemble
    assert ("rule weighted_assembly_graphs:" in log) == graph
    assert "rule run_contrastive_VAE:" in log
    assert "--keepnames -m 2500" in log
    assert "download_genomad_db" not in log
    assert not workflow.exists()


def test_install_without_samples_and_retry(workflow):
    # Isolate the download location from any existing user database.
    for path in ("snakefile.smk", "workflow_config.smk", "pyproject.toml"):
        shutil.copyfile(ROOT / path, path)
    shutil.copytree(
        ROOT / "PlasMAAG", "PlasMAAG", ignore=shutil.ignore_patterns("__pycache__")
    )
    shutil.copytree(ROOT / "config", "config")
    db = Path("genomad_db/genomad_db")
    db.mkdir(parents=True)
    note = db.parent / "notes"
    note.write_text("keep")
    stub(
        "genomad",
        """
import sys
from pathlib import Path
assert sys.argv[1] == "download-database"
db = Path(sys.argv[2]) / "genomad_db"
with open("attempts", "a") as log:
    print("download", file=log)
(db / "genomad_db").write_text("fixture")
if Path("fail").exists():
    sys.exit(1)
(db / "version.txt").write_text("1")
""",
    )
    log = run("--setup_env", "-n")
    assert "download_genomad_db" in log
    assert "rule all:" not in log
    assert not Path("attempts").exists()
    args = ("--setup_env", "--no-conda")
    (db / "genomad_db").touch()
    (db / "version.txt").touch()
    Path("fail").touch()
    run(*args, success=False)
    Path("fail").unlink()
    run(*args)
    run(*args)
    assert note.read_text() == "keep"
    assert (db / "version.txt").read_text() == "1"
    assert Path("attempts").read_text().splitlines() == ["download", "download"]


def test_literal_config_paths(workflow):
    Path("reads").rename("001")
    log = run("-r", "001", "-o", "002", "-t", "1", "-n", "-d", "database")
    assert "002/intermidiate_files" in log


def test_circularize_ignores_unlisted_bams(workflow):
    pytest.importorskip("pysam")
    import testtools

    base = workflow / "intermidiate_files"
    directory = base / "assembly_mapping_output/mapped_sorted"
    directory.mkdir(parents=True)
    shutil.copyfile(testtools.BAM_FILES[0], directory / "0.bam.sort")
    (directory / "stale.bam.sort").write_bytes(b"invalid")
    run(
        "-c",
        "contigs",
        "-o",
        workflow,
        "-d",
        "database",
        "-t",
        "1",
        "--no-conda",
        "-s",
        "circularize --allowed-rules circularize",
    )
    table = base / "circularisation/max_insert_len_50_circular_clusters.tsv.txt"
    assert table.read_text().startswith("clustername\tcontigname\n")


def test_pair_failure_reuses_other_results(workflow):
    base = workflow / "intermidiate_files"
    mapping = base / "assembly_mapping_output"
    mapping.mkdir(parents=True)
    with gzip.open(mapping / "contigs.flt.fna.gz", "wb") as out:
        out.write(b">A\nx\n" * 100000 + b">B\nx\n" * 100000 + b">C\nx\n")

    stub(
        "makeblastdb",
        """
import sys
from pathlib import Path
Path(sys.argv[sys.argv.index("-out") + 1]).write_bytes(sys.stdin.buffer.read())
""",
    )
    stub(
        "blastn",
        """
from pathlib import Path
import sys
query = sys.stdin.read()[1]
db = Path(sys.argv[sys.argv.index("-db") + 1]).read_text()[1]
print(query, "db" + db, 1, 500)
if query + db == "AB" and Path("fail").exists():
    sys.exit(17)
""",
    )
    args = (
        "-c",
        "contigs",
        "-o",
        workflow,
        "-d",
        "database",
        "-t",
        "2",
        "--no-conda",
        "-s",
        "align_all_chunks --keep-going",
    )
    Path("fail").touch()
    run(*args, success=False)
    pairs = base / "blastn/chunk_pairwise"
    completed = {p: p.stat().st_mtime_ns for p in pairs.glob("blast_*.txt")}
    assert len(completed) == 5
    assert not (pairs / "blast_0001_0002.txt").exists()
    (pairs / "blast_9999_9999.txt").write_text("stale\n")
    Path("fail").unlink()
    run(*args)
    assert all(p.stat().st_mtime_ns == t for p, t in completed.items())
    combined = base / "blastn/blastn_all_against_all.txt"
    expected = "".join(f"{a} db{b} 1 500\n" for a in "ABC" for b in "ABC" if a <= b)
    assert combined.read_text() == expected
    assert "Nothing to be done" in run(*args)

    # Rebuilding one database should not invalidate the other columns.
    before = {p: p.stat().st_mtime_ns for p in pairs.glob("blast_*.txt")}
    (pairs / "db_0002").rename(pairs / "saved-db")
    (pairs / "blast_0001_0002.txt").unlink()
    combined.unlink()
    run(*args)
    changed = {p.name for p, t in before.items() if p.stat().st_mtime_ns != t}
    assert changed == {"blast_0001_0002.txt", "blast_0002_0002.txt"}


def test_training_failure_keeps_preprocessed_inputs(workflow):
    pytest.importorskip("pycoverm")
    import testtools
    from vamb.parsebam import Abundance
    from vamb.parsecontigs import Composition

    base = workflow / "intermidiate_files"
    mapping = base / "assembly_mapping_output"
    sorted_bams = mapping / "mapped_sorted"
    sorted_bams.mkdir(parents=True)
    # Match the reference names of the repository's existing BAM fixture.
    shutil.copyfile(testtools.BAM_FILES[0], sorted_bams / "0.bam.sort")
    with gzip.open(mapping / "contigs.flt.fna.gz", "wt") as out:
        for name in testtools.BAM_NAMES:
            out.write(f">{name}\n" + "ACGT" * 501 + "\n")
    neighs = base / "neighs/neighs_intraonly_rm_object_r_0.1.npz"
    neighs.parent.mkdir()
    neighs.touch()
    stub(
        "vamb",
        """
from pathlib import Path
import sys
directory = Path(sys.argv[sys.argv.index("--outdir") + 1])
assert Path(sys.argv[sys.argv.index("--abundance") + 1]).is_file()
assert Path(sys.argv[sys.argv.index("--composition") + 1]).is_file()
(directory / "lengths.npz").touch()
if Path("fail").exists():
    sys.exit(17)
for name in ("community_based_complete", "density"):
    (directory / f"vae_clusters_{name}_unsplit.tsv").touch()
""",
    )
    args = (
        "-c",
        "contigs",
        "-o",
        workflow,
        "-d",
        "database",
        "-t",
        "2",
        "--no-conda",
        "-s",
        "run_contrastive_VAE --allowed-rules vamb_composition vamb_abundance run_contrastive_VAE",
    )
    Path("fail").touch()
    run(*args, success=False)
    directory = base / "contrastive_VAE"
    assert not (directory / "lengths.npz").exists()
    composition = directory / "composition.npz"
    abundance = directory / "abundance.npz"
    metadata = Composition.load(composition).metadata
    assert Abundance.load(abundance, metadata.refhash).nseqs == len(testtools.BAM_NAMES)
    before = [p.stat().st_mtime_ns for p in (composition, abundance)]
    Path("fail").unlink()
    run(*args)
    assert "Nothing to be done" in run(*args)
    log = run(*args, "-v", "--seed 7")
    assert "rule run_contrastive_VAE:" in log
    assert [p.stat().st_mtime_ns for p in (composition, abundance)] == before
    run(*args, "-v", "--seed 7 -z 0.1")
    assert composition.stat().st_mtime_ns == before[0]
    assert abundance.stat().st_mtime_ns != before[1]


def test_database_retry_and_change(workflow):
    base = workflow / "intermidiate_files"
    mapping = base / "assembly_mapping_output"
    mapping.mkdir(parents=True)
    (mapping / "contigs.flt.fna.gz").write_text("input")
    stub(
        "genomad",
        """
from pathlib import Path
import sys
args = sys.argv[2:]
with open("attempts", "a") as log:
    print("--restart" in args, file=log)
out = Path(args[args.index("--threads") - 2])
marker = out / "partial"
if Path("fail").exists():
    marker.write_text("checkpoint")
    sys.exit(1)
assert marker.exists()
(out / "contigs.flt_aggregated_classification/contigs.flt_aggregated_classification.tsv").write_text("done")
""",
    )
    args = (
        "-c",
        "contigs",
        "-o",
        workflow,
        "-t",
        "1",
        "--no-conda",
        "-s",
        "run_geNomad --allowed-rules run_geNomad",
    )
    Path("fail").touch()
    run(*args, "-d", "database", success=False)
    Path("fail").unlink()
    run(*args, "-d", "database")
    assert "Nothing to be done" in run(*args, "-d", "database")
    shutil.copytree("database", "other db")
    Path("fail").touch()
    run(*args, "-d", "other db", success=False)
    Path("fail").unlink()
    run(*args, "-d", "other db")
    assert Path("attempts").read_text().splitlines() == [
        "True",
        "False",
        "True",
        "True",
    ]


def test_results_retry_with_empty_and_single_row_tables(workflow):
    pytest.importorskip("Bio")
    import numpy as np

    workflow = workflow / "unsplit.tsv"
    base = workflow / "intermidiate_files"
    mapping = base / "assembly_mapping_output"
    vae = base / "contrastive_VAE"
    mapping.mkdir(parents=True)
    vae.mkdir()
    with gzip.open(mapping / "contigs.flt.fna.gz", "wt") as out:
        out.write(">S0Ctest\nACGT\n")
    (mapping / "contigs.names.sorted").write_text("S0Ctest\n")
    np.savez(vae / "composition.npz", identifiers=["S0Ctest"], lengths=[4])
    np.savez(vae / "lengths.npz", [4])
    header = "clustername\tcontigname\n"
    for name in ("community_based_complete", "density"):
        (vae / f"vae_clusters_{name}_unsplit.tsv").write_text(header + "one\tS0Ctest\n")
    circular = base / "circularisation/max_insert_len_50_circular_clusters.tsv.txt"
    circular.parent.mkdir()
    circular.write_text(header)
    checks = base / "rule_completed_checks"
    for rule in (
        "run_contrastive_VAE",
        "run_geNomad",
        "circularisation/circularisation",
    ):
        marker = checks / f"{rule}.finished"
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.touch()
    scores = (
        base
        / "geNomad/contigs.flt_aggregated_classification/contigs.flt_aggregated_classification.tsv"
    )
    scores.parent.mkdir(parents=True)
    scores.write_text("name\torg\tpla\tvir\nS0Ctest\t0.1\t0.9\t0.0\n")
    results = workflow / "results"
    results.mkdir()
    note = results / "notes"
    note.write_text("keep")
    args = (
        "-c",
        "contigs",
        "-o",
        workflow,
        "-t",
        "1",
        "--no-conda",
        "-s",
        "all --allowed-rules all classify_bins_with_geNomad merge_circular_with_graph_clusters",
    )
    run(*args)
    (results / "plasmid_scores.tsv").unlink()
    run(*args)
    assert note.read_text() == "keep"
    candidate = results / "candidate_plasmids/S0Cone_plas.fna"
    assert candidate.read_text().count(">S0Ctest") == 1
    assert (results / "candidate_virus.tsv").read_text() == header
    assert "Nothing to be done" in run(*args)


@pytest.mark.parametrize(
    "filename,setting,rule",
    [
        (
            "snakefile_map_reads_to_contigs.smk",
            "contigs_file=contigs.fasta",
            "Strobealign_bam_default",
        ),
        (
            "snakefile_map_reads_to_contigs_only_coverage.smk",
            None,
            "coverage",
        ),
        ("snakefile_shir.smk", "protein_file=contigs.fasta", "chunk_contigs"),
    ],
)
def test_auxiliary_dryruns(workflow, filename, setting, rule):
    if filename.endswith("only_coverage.smk"):
        path = (
            workflow
            / "intermidiate_files/assembly_mapping_output/mapped_sorted/sample0.bam.sort"
        )
        path.parent.mkdir(parents=True)
        path.touch()
    result = subprocess.run(
        [
            "snakemake",
            "-n",
            "--cores",
            "1",
            "-s",
            ROOT / filename,
            "--config",
            "read_file=reads",
            *([setting] if setting else []),
            f"output_directory={workflow}",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stdout
    assert rule in result.stdout
