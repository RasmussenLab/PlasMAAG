include: "workflow_config.smk"

rulename = "all"
rule all:
    input:
        finished = INTERMEDIATE / "rule_completed_checks/run_VAE.finished"

if not config.get("contigs_file"):
    raise WorkflowError("Set contigs_file to the path of the reference file.")
CONTIGS_FILE = config["contigs_file"]
MIN_READ_MAP_ID=0.90
SECONDARY_ALIGNMENTS_N=100
# Run strobealign to get the abundances
rulename = "Strobealign_bam_default"
rule Strobealign_bam_default:
        input:
            fw = read_fw,
            rv = read_rv,
            contigs = CONTIGS_FILE
        output:
            INTERMEDIATE / "assembly_mapping_output/mapped/{id}.bam",
            INTERMEDIATE / "rule_completed_checks/mapped/Strobealign_bam_default_{id}.finished"
        threads: threads_fn(rulename)
        resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
        benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
        log: LOGS / ("intermidiate_files_{id}_" + rulename)
        conda: rule_env("strobe_env.yaml")
        shell:
            """
            strobealign -N {SECONDARY_ALIGNMENTS_N} -t {threads} {input.contigs:q} {input.fw:q} {input.rv:q} > {output[0]:q} 2> {log:q} ## we should include secondary alignments next time so we can have a bettter estimate of the coverage and presence
            touch {output[1]:q}
            """

# Sort the bam files and index them
rulename="sort"
rule sort:
    input:
        INTERMEDIATE / "assembly_mapping_output/mapped/{id}.bam",
        INTERMEDIATE / "rule_completed_checks/mapped/Strobealign_bam_default_{id}.finished"
    output:
        INTERMEDIATE / "assembly_mapping_output/mapped_sorted/{id}.bam.sort",
        INTERMEDIATE / "rule_completed_checks/mapped_sort/sort_{id}.finished"
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        """
    samtools view -b -q 20 -F 4 {input[0]:q} 2> {log:q} \
    | samtools sort --threads {threads} -o {output[0]:q} 2>> {log:q}
    samtools index {output[0]:q} 2>> {log:q}
    touch {output[1]:q}
    """

# extract coverage
rulename="coverage"
rule coverage:
    input:
        INTERMEDIATE / "assembly_mapping_output/mapped_sorted/{id}.bam.sort",
        INTERMEDIATE / "rule_completed_checks/mapped_sort/sort_{id}.finished"
    output:
        INTERMEDIATE / "assembly_mapping_output/coverages/{id}_coverage.txt",
        INTERMEDIATE / "rule_completed_checks/coverage/coverage_{id}.finished"
    threads: threads_fn("coverage")
    resources: walltime = walltime_fn("coverage"), mem_gb = mem_gb_fn("coverage")
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        """
        samtools coverage {input[0]:q} | awk '$6 > 0' >  {output[0]:q} 2> {log:q}
        touch {output[1]:q}
        """

# 7. Run vamb to merge, split, and expand the hoods
rulename = "run_contrastive_VAE"
rule run_contrastive_VAE:
    input:
        contigs = CONTIGS_FILE,
        bamfiles = SORTED_BAMS,
        coverages_log = expand(INTERMEDIATE / "rule_completed_checks/coverage/coverage_{id}.finished", id=list(samples)),
        bamfiles_log = expand(INTERMEDIATE / "rule_completed_checks/mapped_sort/sort_{id}.finished", id=list(samples))
    output:
        directory = directory(VAE),
        finished = INTERMEDIATE / "rule_completed_checks/run_VAE.finished",
    params:
        cuda = "--cuda" if CUDA else "",
        args = PLAMB_PARAMS,
        preload = PLAMB_PRELOAD,
        minlen = MIN_CONTIG_LEN,
    threads: threads_fn(rulename)
    resources: walltime = walltime_fn(rulename), mem_gb = mem_gb_fn(rulename)
    benchmark: BENCHMARKS / ("intermidiate_files_" + rulename)
    log: LOGS / ("intermidiate_files_" + rulename)
    shell:
        """
        {params.preload}
        vamb bin default --outdir {output.directory:q} --fasta {input.contigs:q} -p {threads} -e 2 -q 1 -z {MIN_READ_MAP_ID} --bamfiles {input.bamfiles:q}\
        -m {params.minlen:q} {params.args:q}\
         {params.cuda:q} &> {log:q}
        touch {output.finished:q}
        """
