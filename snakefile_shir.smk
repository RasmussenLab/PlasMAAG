import itertools
from pathlib import Path
from snakemake.io import glob_wildcards

configfile: Path(workflow.basedir) / "config/config_shir.yaml"
if not config.get("protein_file"):
    raise WorkflowError("Set protein_file to the input FASTA path.")

OUTDIR = Path(config.get("output_directory") or ".")
LOGS = Path(config.get("log", OUTDIR / "log"))
BENCHMARKS = Path(config.get("benchmark", OUTDIR / "benchmark"))
CHUNK_DIR = OUTDIR / "contig_chunks"
CHUNK_PATTERN = str(CHUNK_DIR / "contigs_chunk_{id}.faa")
PAIRS = OUTDIR / "intermidiate_files/fasta36/chunk_pairwise"
CHECKS = OUTDIR / "intermidiate_files/rule_completed_checks"

def resource(name, key):
    return config.get(name, {}).get(key, config["default_" + key])

rule all:
    input:
        CHECKS / "fasta36/align_contigs.finished"

rulename = "chunk_contigs"
checkpoint chunk_contigs:
    input: config["protein_file"]
    output:
        directory(CHUNK_DIR),
        CHECKS / "chunk_contigs.finished"
    threads: resource(rulename, "threads")
    resources:
        walltime = resource(rulename, "walltime"),
        mem_gb = resource(rulename, "mem_gb")
    benchmark: BENCHMARKS / ("intermidiate_files" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        r"""
        mkdir -p {output[0]:q}
        awk -v prefix={output[0]:q}/contigs_chunk_ -v chunk_size=5000 '
        /^>/ {{
            if (count % chunk_size == 0) {{
                if (out) close(out)
                out = sprintf("%s%04d.faa", prefix, ++file_id)
            }}
            count++
        }}
        {{ print > out }}
        END {{ if (!out) exit 1 }}
        ' {input:q} 2> {log:q}
        touch {output[1]:q}
        """

def chunk_pairs(wildcards):
    checkpoints.chunk_contigs.get()
    ids = sorted(glob_wildcards(CHUNK_PATTERN, followlinks=False).id)
    if not ids:
        raise WorkflowError(f"No chunks found in {CHUNK_DIR}")
    return [
        str(PAIRS / f"fasta36_{a}_{b}.txt")
        for a, b in itertools.combinations_with_replacement(ids, 2)
    ]

rulename = "align_contigs_per_chunk"
rule align_contigs_per_chunk:
    input:
        CHUNK_PATTERN.format(id="{a}"),
        CHUNK_PATTERN.format(id="{b}")
    output:
        PAIRS / "fasta36_{a}_{b}.txt"
    params: executable = config.get("fasta36", "fasta36")
    threads: resource(rulename, "threads")
    resources:
        walltime = resource(rulename, "walltime"),
        mem_gb = resource(rulename, "mem_gb")
    benchmark: BENCHMARKS / ("intermidiate_files_{a}_{b}_" + rulename)
    log: LOGS / ("intermidiate_files_{a}_{b}_" + rulename)
    shell:
        "{params.executable:q} -T {threads} -C 200 -m 8 {input[0]:q} {input[1]:q} > {output:q} 2> {log:q}"

rulename = "align_all_chunks"
rule align_all_chunks:
    input: chunk_pairs
    output:
        OUTDIR / "intermidiate_files/fasta36/fasta36_all_against_all.txt",
        CHECKS / "fasta36/align_contigs.finished"
    threads: resource(rulename, "threads")
    resources:
        walltime = resource(rulename, "walltime"),
        mem_gb = resource(rulename, "mem_gb")
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    script: "files_used_in_snakemake_workflow/merge_chunks.py"
