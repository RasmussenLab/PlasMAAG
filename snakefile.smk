import argparse
import itertools
import os
from pathlib import Path

from snakemake.io import glob_wildcards
from PlasMAAG.environment import database_files, validate_database

include: "workflow_config.smk"

# N2V parameters
N2V_NZ = config.get("n2v_nz", "weight")
N2V_ED = config.get("n2v_ed", 32)
N2V_WL = config.get("n2v_wl", 10)
N2V_NW = config.get("n2v_nw", 50)
N2V_WS = config.get("n2v_ws", 10)
N2V_P = config.get("n2v_p", 0.1)
N2V_Q = config.get("n2v_q", 2.0)
N2V_FIXED_SEED = config.get("n2v_fixed_seed", False)

# Only options affecting preprocessing belong in its cache key.
prep_parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
prep_parser.add_argument("-m", type=int, default=MIN_CONTIG_LEN)
prep_parser.add_argument("-z", type=float, default=0.0)
prep_parser.add_argument("--norefcheck", action="store_true")
prep, _ = prep_parser.parse_known_args(PLAMB_PARAMS)
NEIGHS_R = str(float(config.get("neighs_r", 0.1)))
MAX_INSERT_SIZE_CIRC = int(config.get("max_insert_size_circ", 50))
GENOMAD_THR = str(float(config.get("genomad_thr", 0.75)))
GENOMAD_THR_CIRC = str(min(float(config.get("genomad_thr_circ", 0.5)), float(GENOMAD_THR)))

MEGAHIT = "read_contig" in modes
ASSEMBLY = MAPPING / ("assembly_{id}" if MEGAHIT else "spades_{id}")
def assembly_file(name):
    if "read_assembly_dir" in modes:
        return lambda wc: Path(samples[wc.id]["assembly_dir"]) / name
    return ASSEMBLY / name

contigs = (lambda wc: samples[wc.id]["contigs"]) if MEGAHIT else assembly_file("contigs.fasta")
assembly_graph = assembly_file("assembly_graph_after_simplification.gfa")
contigs_paths = assembly_file("contigs.paths")

PLASMID_PREFIX = f"vae_clusters_graph_thr_{GENOMAD_THR}_candidate_plasmids"
OTHER_PREFIX = f"vae_clusters_density_split_geNomadplasclustercontigs_extracted_thr_{GENOMAD_THR}_thrcirc_{GENOMAD_THR_CIRC}"

rulename = "all"
rule all:
    input:
        candidate_plasmids = VAE / f"{PLASMID_PREFIX}.tsv",
        candidate_genomes = VAE / f"{OTHER_PREFIX}_organisms.tsv",
        candidate_virus = VAE / f"{OTHER_PREFIX}_virus.tsv",
        candidate_genomes_scores = VAE / f"{OTHER_PREFIX}_gN_scores.tsv",
        candidate_plasmids_scores = VAE / f"{PLASMID_PREFIX}_gN_scores.tsv",
        contigs = MAPPING / "contigs.flt.fna.gz",
        composition = VAE / "composition.npz",
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    output:
        candidate_plasmids = RESULTS / "candidate_plasmids.tsv",
        candidate_genomes = RESULTS / "candidate_genomes.tsv",
        candidate_virus = RESULTS / "candidate_virus.tsv",
        plasmid_scores = RESULTS / "plasmid_scores.tsv",
        nonplasmid_scores = RESULTS / "virus_genomes_scores.tsv",
        plasmids = directory(RESULTS / "candidate_plasmids"),
        genomes = directory(RESULTS / "candidate_genomes"),
        viruses = directory(RESULTS / "candidate_virus"),
    params:
        path = SRC_DIR / "write_candidate_bins_virus.py",
        results_dir = RESULTS,
    shell:
        """
        cp {input.candidate_plasmids:q} {output.candidate_plasmids:q}
        cp {input.candidate_genomes:q} {output.candidate_genomes:q}
        cp {input.candidate_virus:q} {output.candidate_virus:q}
        cp {input.candidate_genomes_scores:q} {output.nonplasmid_scores:q}
        cp {input.candidate_plasmids_scores:q} {output.plasmid_scores:q}
        python {params.path:q} --cls_pl {output.candidate_plasmids:q} --cls_org {output.candidate_genomes:q} --cls_vir {output.candidate_virus:q} --contigs {input.contigs:q} --outdir {params.results_dir:q} --composition {input.composition:q} &> {log:q}
        """

# A partial download can leave directories behind. Track the actual files.
# An installed wheel may be in a read-only prefix. Keep supporting databases
# already installed next to an editable checkout.
if config.get("genomad_database") is not None:
    DB_DIR = Path(config["genomad_database"])
    validate_database(DB_DIR)
else:
    DB_ROOT = THIS_FILE_DIR / "genomad_db"
    if not DB_ROOT.exists() and not (THIS_FILE_DIR / "pyproject.toml").exists():
        DB_ROOT = Path(os.getenv("XDG_CACHE_HOME") or Path.home() / ".cache") / "PlasMAAG"
    DB_DIR = DB_ROOT / "genomad_db"

DB_INPUT = database_files(DB_DIR)
if all(path.is_file() and path.stat().st_size for path in DB_INPUT):
    # An existing database is an input, even during a forced workflow run.
    rule download_genomad_db:
        input: DB_INPUT
else:
    # Snakemake only applies ensure(non_empty=True) to newly produced output.
    # A pair of pre-existing, empty files would otherwise look up to date.
    if all(path.is_file() for path in DB_INPUT) and not config.get("should_install_genomad"):
        raise WorkflowError(f"Empty database files in {DB_DIR}. Run PlasMAAG --setup_env to repair them.")
    rulename = "download_genomad_db"
    rule download_genomad_db:
        output: [ensure(path, non_empty=True) for path in DB_INPUT]
        params: destination = DB_DIR.parent
        threads: 1
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        conda: rule_env("genomad.yaml")
        shell:
            "genomad download-database {params.destination:q}"

# If only reads are passed run metaspades to assemble the reads
if "read_file" in modes:
    rulename = "spades"
    rule spades:
        input:
           fw = read_fw,
           rv = read_rv,
        output:
           outfile = ASSEMBLY / "contigs.fasta",
           graph = ASSEMBLY / "assembly_graph_after_simplification.gfa",
           graphinfo = ASSEMBLY / "contigs.paths",
        params: outdir = ASSEMBLY
        threads: threads_fn(rulename)
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
        log: LOGS / ("intermidiate_files_{id}_" + rulename)
        conda: rule_env("spades_env.yaml")
        shell:
           "spades.py --meta "
           "-o {params.outdir:q} -1 {input.fw:q} -2 {input.rv:q} "
           "-t {threads} --memory {resources.mem_gb} &> {log:q} "

# Rename the contigs to keep sample information for later use
rulename = "rename_contigs"
rule rename_contigs:
    input:
        contigs,
    output:
        ASSEMBLY / "contigs.renamed.fasta"
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        ("gzip -cdf -- {input:q} | sed 's/ /_/g; s/^>/>S{wildcards.id}C/' > {output:q} 2> {log:q}"
         if MEGAHIT else "sed 's/^>/>S{wildcards.id}C/' {input:q} > {output:q} 2> {log:q}")

rulename = "filter_sample_contigs"
rule filter_sample_contigs:
    input: ASSEMBLY / "contigs.renamed.fasta",
    output: ASSEMBLY / "contigs.flt.fna.gz"
    params: script = SRC_DIR / "concatenate.py", minlen = MIN_CONTIG_LEN
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        "python {params.script:q} {output:q} {input:q} --keepnames -m {params.minlen:q} &> {log:q} "


# Cat the contigs together in one file to later map each pair of reads against all the contigs together
rulename = "cat_contigs"
rule cat_contigs:
    input: expand(ASSEMBLY / "contigs.renamed.fasta", id=list(samples)),
    output: OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.flt.fna.gz"
    params: script = SRC_DIR / "concatenate.py", minlen = MIN_CONTIG_LEN
    benchmark: BENCHMARKS / ("intermidiate_files" + rulename)
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        "python {params.script:q} {output:q} {input:q} --keepnames -m {params.minlen:q} &> {log:q} "

CHUNK_DIR = MAPPING / "contig_chunks"
CHUNK_PATTERN = str(CHUNK_DIR / "contigs_chunk_{id}.flt.fna.gz")
PAIR_DIR = INTERMEDIATE / "blastn/chunk_pairwise"

rulename = "chunk_contigs"
checkpoint chunk_contigs:
    input: MAPPING / "contigs.flt.fna.gz"
    output:
        directory(CHUNK_DIR),
        CHECKS / "chunk_contigs.finished"
    benchmark: BENCHMARKS / ("intermidiate_files" + rulename)
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        r"""
        mkdir -p {output[0]:q}
        gzip -dc {input:q} | (
        cd {output[0]:q}
        awk -v prefix="contigs_chunk_" -v chunk_size=100000 '
        /^>/ {{
            if (count % chunk_size == 0) {{
                if (out && close(out) != 0) exit 1
                chunk = sprintf("%s%04d.flt.fna", prefix, ++file_id)
                out = "gzip > " chunk ".gz"
            }}
            count++
        }}
        {{ print | out }}
        END {{ if (!out || close(out) != 0) exit 1 }}
        '
        ) 2> {log:q}
        touch {output[1]:q}
        """

def chunk_pairs(wildcards):
    checkpoints.chunk_contigs.get()
    ids = sorted(glob_wildcards(CHUNK_PATTERN, followlinks=False).id)
    if not ids:
        raise WorkflowError(f"No chunks found in {CHUNK_DIR}")
    return [
        str(PAIR_DIR / f"blast_{a}_{b}.txt")
        for a, b in itertools.combinations_with_replacement(ids, 2)
    ]

# Extract the contigs names for later use
rulename = "get_contig_names"
rule get_contig_names:
    input:
        OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.flt.fna.gz"
    output:
        OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.names.sorted"
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        "gunzip -dc {input:q} | grep '>' | sed 's/>//' > {output:q} 2> {log:q} "

# Run strobealign to get the abundances
rulename = "Strobealign_bam_default"
rule Strobealign_bam_default:
        input:
            fw = read_fw,
            rv = read_rv,
            contig = OUTDIR /"intermidiate_files/assembly_mapping_output/contigs.flt.fna.gz",
        output:
            OUTDIR / "intermidiate_files/assembly_mapping_output/mapped/{id}.bam",
            OUTDIR / "intermidiate_files/rule_completed_checks/mapped/Strobealign_bam_default_{id}.finished"
        threads: threads_fn(rulename)
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
        log: LOGS / ("intermidiate_files_{id}_" + rulename)
        conda: rule_env("strobe_env.yaml")
        shell:
            """
            strobealign -t {threads} {input.contig:q} {input.fw:q} {input.rv:q} > {output[0]:q} 2> {log:q}
            touch {output[1]:q}
            """

# Sort the bam files and index them
rulename = "sort"
rule sort:
    input:
        OUTDIR / "intermidiate_files/assembly_mapping_output/mapped/{id}.bam",
        OUTDIR / "intermidiate_files/rule_completed_checks/mapped/Strobealign_bam_default_{id}.finished"
    output:
        OUTDIR / "intermidiate_files/assembly_mapping_output/mapped_sorted/{id}.bam.sort",
        OUTDIR /"intermidiate_files/rule_completed_checks/mapped_sort/sort_{id}.finished"
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        """
    samtools sort --threads {threads} {input[0]:q} -o {output[0]:q} 2> {log:q}
    samtools index {output[0]:q} 2>> {log:q}
    touch {output[1]:q}
    """

# 0. Look for contigs circularizable
rulename = "circularize"
rule circularize:
    input:
        bamfiles = SORTED_BAMS,
    output:
        os.path.join(OUTDIR,"intermidiate_files",'circularisation','max_insert_len_%i_circular_clusters.tsv.txt'%MAX_INSERT_SIZE_CIRC),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/circularisation/circularisation.finished')
    params:
        path = os.path.join(SRC_DIR, 'circularisation.py'),
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        python {params.path:q} --bamfiles {input.bamfiles:q} --threads {threads} --outcls {output[0]:q} --max_insert {MAX_INSERT_SIZE_CIRC} &> {log:q}
        touch {output[1]:q}
        """


# Each pair (a, b) depends only on query a and the database for b.
rulename = "makeblastdbs"
rule makeblastdbs:
    input: CHUNK_PATTERN
    output: directory(PAIR_DIR / "db_{id}")
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    log: LOGS / ("intermidiate_files_{id}" + rulename)
    shell:
        """
        mkdir -p {output:q}
        gzip -dc {input:q} | makeblastdb -in - -dbtype nucl -out {output:q}/contigs -title contigs_chunk_{wildcards.id}.db &> {log:q}
        """

rulename = "align_contigs_per_chunk"
rule align_contigs_per_chunk:
    input:
        query = CHUNK_PATTERN.format(id="{a}"),
        db = PAIR_DIR / "db_{b}"
    output:
        PAIR_DIR / "blast_{a}_{b}.txt"
    threads: threads_fn(rulename)
    resources:
        walltime = walltime_fn(rulename),
        mem_gb  = mem_gb_fn(rulename)
    benchmark:
        BENCHMARKS / ("intermidiate_files_{a}_{b}_" + rulename)
    log: LOGS / ("intermidiate_files_{a}_{b}_" + rulename)
    shell:
        """
        gzip -dc {input.query:q} |
        blastn -query - -db {input.db:q}/contigs -outfmt 6 -perc_identity 95 -num_threads {threads} -max_hsps 1000000 2> {log:q} |
        awk '$1 != $2 && $4 >= 500' > {output:q}
        """

rulename = "align_all_chunks"
rule align_all_chunks:
    input: chunk_pairs
    output:
        os.path.join(OUTDIR, "intermidiate_files", "blastn", "blastn_all_against_all.txt"),
        os.path.join(OUTDIR, "intermidiate_files", "rule_completed_checks/blastn/align_contigs.finished")
    threads: threads_fn(rulename)
    resources:
        walltime = walltime_fn(rulename),
        mem_gb = mem_gb_fn(rulename)
    benchmark:
        BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    script: "files_used_in_snakemake_workflow/merge_chunks.py"

if not MEGAHIT:
    ## 2. Generate nx graph per sample for graphs from gfa assembly graphs for each "sample"
    rulename = "weighted_assembly_graphs"
    rule weighted_assembly_graphs:
        input:
            graph = assembly_graph,
            graphinfo  = contigs_paths
        output:
            os.path.join(OUTDIR,"intermidiate_files",'assembly_graphs','{id}.pkl'),
            os.path.join(OUTDIR,"intermidiate_files", 'rule_completed_checks','assembly_graph_processing','weighted_assembly_graphs_{id}.finished'),
        params:
            path = os.path.join(SRC_DIR, 'process_gfa.py'),
            minlen = MIN_CONTIG_LEN,
        threads: threads_fn(rulename)
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
        log: LOGS / ("intermidiate_files_{id}_" + rulename)
        shell:
            """
            python {params.path:q} --gfa {input[0]:q} --paths {input[1]:q} -s {wildcards.id} -m {params.minlen:q}  --out {output[0]:q} &> {log:q} \
            && touch {output[1]:q}
            """

# 3. Genereate nx graph from the alignment graph
rulename = "weighted_alignment_graph"
rule weighted_alignment_graph:
    input:
        os.path.join(OUTDIR,"intermidiate_files",'blastn','blastn_all_against_all.txt'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/blastn/align_contigs.finished')
    output:
        os.path.join(OUTDIR,"intermidiate_files",'alignment_graph','alignment_graph.pkl'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks','alignment_graph_processing','weighted_alignment_graph.finished')
    params:
        path = os.path.join(SRC_DIR, 'process_blastout.py'),
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        python {params.path:q} --blastout {input[0]:q} --out {output[0]:q} --minid 98 &> {log:q}
        touch {output[1]:q}
        """

if MEGAHIT:
    GRAPH = INTERMEDIATE / "alignment_graph/alignment_graph.pkl"
    GRAPH_DONE = CHECKS / "alignment_graph_processing/weighted_alignment_graph.finished"
else:
    GRAPH = INTERMEDIATE / "assembly_alignment_graph.pkl"
    GRAPH_DONE = CHECKS / "create_assembly_alignment_graph.finished"

    # 4. Produce assembly-alignment graph from merging assembly graph and alignment graph.
    rulename = "create_assembly_alignment_graph"
    rule create_assembly_alignment_graph:
        input:
            assembly_graph_files = expand(os.path.join(OUTDIR,"intermidiate_files",'assembly_graphs','{id}.pkl'), id=list(samples)),
            alignment_graph_file = os.path.join(OUTDIR,"intermidiate_files",'alignment_graph','alignment_graph.pkl'),
            weighted_alignment_graph_finished_log = os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks','alignment_graph_processing','weighted_alignment_graph.finished'),
            weighted_assembly_graphs_all_samples_finished_log = expand(os.path.join(OUTDIR,"intermidiate_files", 'rule_completed_checks','assembly_graph_processing','weighted_assembly_graphs_{id}.finished'), id=list(samples)),
        output:
            os.path.join(OUTDIR,"intermidiate_files",'assembly_alignment_graph.pkl'),
            os.path.join(OUTDIR,"intermidiate_files", 'rule_completed_checks','create_assembly_alignment_graph.finished')
        params:
            path = os.path.join(SRC_DIR, 'merge_assembly_alignment_graphs.py'),
        threads: threads_fn(rulename)
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
        log: LOGS / ("intermidiate_files_" + rulename)
        shell:
            """
            python {params.path:q} --graph_alignment {input.alignment_graph_file:q}  --graphs_assembly {input.assembly_graph_files:q} --out {output[0]:q}  &> {log:q}
            touch {output[1]:q}
            """

## 5. Run n2v on the per sample assembly graphs
rulename = "n2v_assembly_alignment_graph"
rule n2v_assembly_alignment_graph:
    input:
        GRAPH,
        GRAPH_DONE,
        contig_names_file = OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.names.sorted"
    output:
        os.path.join(OUTDIR,"intermidiate_files",'n2v','assembly_alignment_graph_embeddings','embeddings.npz'),
        os.path.join(OUTDIR,"intermidiate_files",'n2v','assembly_alignment_graph_embeddings','contigs_embedded.txt'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks','n2v','n2v_assembly_alignment_graph.finished')
    params:
        path = os.path.join(SRC_DIR, 'fastnode2vec_args.py'),
        embs = INTERMEDIATE / "n2v/assembly_alignment_graph_embeddings",
        options = ["--ed", N2V_ED, "--nw", N2V_NW, "--ws", N2V_WS, "--wl", N2V_WL,
                   "-p", N2V_P, "-q", N2V_Q, "--normE", N2V_NZ],
        repro = "--repro" if N2V_FIXED_SEED else "",
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    conda: rule_env("node2vec.yaml")
    shell:
        """
        python {params.path:q} -G {input[0]:q} {params.options:q} --threads {threads} --outdirembs {params.embs:q} --contignames {input.contig_names_file:q} {params.repro:q} &> {log:q}
        touch {output[2]:q}
        """

# 6. Extract neighbourhoods from assembly-alignment graph n2v embeddings
rulename = "extract_neighs_from_n2v_embeddings"
rule extract_neighs_from_n2v_embeddings:
    input:
        os.path.join(OUTDIR,"intermidiate_files",'n2v','assembly_alignment_graph_embeddings','embeddings.npz'),
        os.path.join(OUTDIR,"intermidiate_files",'n2v','assembly_alignment_graph_embeddings','contigs_embedded.txt'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks','n2v','n2v_assembly_alignment_graph.finished'),
        GRAPH,
        contig_names_file = OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.names.sorted"
    output:
        os.path.join(OUTDIR,"intermidiate_files",'neighs','neighs_intraonly_rm_object_r_%s.npz'%NEIGHS_R),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks','neighs','extract_neighs_from_n2v_embeddings.finished')
    params:
        path = SRC_DIR / 'embeddings_to_neighs.py',
        outdir = INTERMEDIATE / 'neighs',
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        python {params.path:q} --embs {input[0]:q} --contigs_embs {input[1]:q}\
         --contignames {input.contig_names_file:q} -g {input[3]:q} -r {NEIGHS_R} --neighs_outdir {params.outdir:q} &> {log:q}
        touch {output[1]:q}
        """

# Reuse completed inputs across failed training runs and training parameter changes.
rulename = "vamb_composition"
rule vamb_composition:
    input: MAPPING / "contigs.flt.fna.gz"
    output: VAE / "composition.npz"
    params: minlen = prep.m
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / "intermidiate_files_vamb_composition"
    script: "files_used_in_snakemake_workflow/vamb_composition.py"

rulename = "vamb_abundance"
rule vamb_abundance:
    input:
        composition = VAE / "composition.npz",
        bamfiles = SORTED_BAMS,
    output: VAE / "abundance.npz"
    params:
        minid = prep.z,
        verify = not prep.norefcheck,
        cache = VAE / "tmp/pycoverm",
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    log: LOGS / "intermidiate_files_vamb_abundance"
    script: "files_used_in_snakemake_workflow/vamb_abundance.py"

rulename = "run_contrastive_VAE"
rule run_contrastive_VAE:
    input:
        composition = VAE / "composition.npz",
        abundance = VAE / "abundance.npz",
        nb_file = INTERMEDIATE / "neighs" / f"neighs_intraonly_rm_object_r_{NEIGHS_R}.npz",
    output:
        finished = CHECKS / "run_contrastive_VAE.finished",
        lengths = VAE / "lengths.npz",
        vae_clusters = VAE / "vae_clusters_community_based_complete_unsplit.tsv",
        density = VAE / "vae_clusters_density_unsplit.tsv",
    params:
        outdir = VAE,
        cuda = "--cuda" if CUDA else "",
        args = PLAMB_PARAMS,
        preload = PLAMB_PRELOAD,
        minlen = prep.m,
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        {params.preload}
        vamb bin contr_vamb --allow-existing-outdir --outdir {params.outdir:q} --composition {input.composition:q} --abundance {input.abundance:q} -p {threads} \
          --neighs {input.nb_file:q} -m {params.minlen:q} {params.args:q} {params.cuda:q} &> {log:q}
        touch {output.finished:q}
        """


# 8. Merge graph clustes with circular clusters
rulename = "merge_circular_with_graph_clusters"
rule merge_circular_with_graph_clusters:
    input:
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/run_contrastive_VAE.finished'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/circularisation/circularisation.finished'),
        os.path.join(OUTDIR,"intermidiate_files",'circularisation','max_insert_len_%i_circular_clusters.tsv.txt'%MAX_INSERT_SIZE_CIRC),
        vae_clusters = os.path.join(OUTDIR, 'intermidiate_files','contrastive_VAE/vae_clusters_community_based_complete_unsplit.tsv')
    output:
        os.path.join(OUTDIR,'intermidiate_files','contrastive_VAE','vae_clusters_community_based_complete_and_circular_unsplit.tsv'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/merge_circular_with_graph_clusters.finished')
    params:
        path=os.path.join(SRC_DIR, 'merge_circular_plamb_clusters.py'),
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        python {params.path:q} --cls_plamb {input.vae_clusters:q} --cls_circular {input[2]:q} --outcls {output[0]:q} &> {log:q}
        touch {output[1]:q}
        """
# 9. Run geNomad to get contig plasmid, chromosome, and virus classificaiton scores
rulename = "run_geNomad"
rule run_geNomad:
    input:
        contigs = OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.flt.fna.gz",
        geNomad_db = DB_INPUT
    output:
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/run_geNomad.finished'),
        os.path.join(OUTDIR,"intermidiate_files",'geNomad','contigs.flt_aggregated_classification','contigs.flt_aggregated_classification.tsv')
    params:
        outdir = INTERMEDIATE / "geNomad",
        database = DB_DIR,
        state = INTERMEDIATE / "geNomad/.plasmaag-inputs",
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    conda: rule_env("genomad.yaml")
    shell:
        """
        # geNomad checks the input itself but does not include the database
        # path in its restart decision. Only reuse work from matching inputs.
        state=$(stat -Lc '%n %i %s %y %z' -- {input:q})
        restart=()
        if [[ ! -f {params.state:q} ]] || [[ "$(cat {params.state:q})" != "$state" ]]; then
            restart=(--restart)
            # A fresh run may resume immediately. After switching databases,
            # old files can survive a failed --restart, so invalidate them
            # until the new run has completed.
            if [[ -n "$(find {params.outdir:q} -type f -print -quit)" ]]; then
                : > {params.state:q}
            else
                printf '%s\\n' "$state" > {params.state:q}
            fi
        fi
        genomad end-to-end "${{restart[@]}}" {input.contigs:q} {params.outdir:q} {params.database:q} --threads {threads} &> {log:q}
        printf '%s\\n' "$state" > {params.state:q}
        touch {output[0]:q}
        """

# 10. Classify bins/clusters into plasmid/organism/virus bins/clusters
rulename = "classify_bins_with_geNomad"
rule classify_bins_with_geNomad:
    input:
        os.path.join(OUTDIR,"intermidiate_files",'geNomad','contigs.flt_aggregated_classification','contigs.flt_aggregated_classification.tsv'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/run_contrastive_VAE.finished'),
        os.path.join(OUTDIR,"intermidiate_files",'rule_completed_checks/run_geNomad.finished'),
        contignames = OUTDIR / "intermidiate_files/assembly_mapping_output/contigs.names.sorted",
        lengths = os.path.join(OUTDIR,"intermidiate_files",'contrastive_VAE','lengths.npz'),
        comm_clusters = os.path.join(OUTDIR,'intermidiate_files','contrastive_VAE','vae_clusters_community_based_complete_and_circular_unsplit.tsv'),
        composition = os.path.join(OUTDIR,'intermidiate_files','contrastive_VAE','composition.npz'),
        density = VAE / "vae_clusters_density_unsplit.tsv",
    output:
        VAE / f"{PLASMID_PREFIX}.tsv",
        CHECKS / "classify_bins_with_geNomad.finished",
        candidate_genomes = VAE / f"{OTHER_PREFIX}_organisms.tsv",
        candidate_virus = VAE / f"{OTHER_PREFIX}_virus.tsv",
        candidate_genomes_scores = VAE / f"{OTHER_PREFIX}_gN_scores.tsv",
        candidate_plasmids_scores = VAE / f"{PLASMID_PREFIX}_gN_scores.tsv",
    params:
        path = os.path.join(SRC_DIR, 'classify_bins_with_geNomad_vir.py'),
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        python {params.path:q} --clusters {input.comm_clusters:q} \
         --dflt_cls {input.density:q} --scores {input[0]:q} --outp {output[0]:q} \
         --composition {input.composition:q} --thr {GENOMAD_THR} --thr_circ {GENOMAD_THR_CIRC} &> {log:q}
        touch {output[1]:q}
        """
