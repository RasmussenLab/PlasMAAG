include: "workflow_config.smk"

rulename = "all"
rule all:
    input:
        coverages_log = expand(INTERMEDIATE / "rule_completed_checks/coverages_mapq/coverage_{id}.finished", id=list(samples)),


# extract coverage
rulename="coverage"
rule coverage:
    input:
        bam_file = INTERMEDIATE / "assembly_mapping_output/mapped_sorted/{id}.bam.sort"
    output:
        INTERMEDIATE / "assembly_mapping_output/coverages_mapq/{id}_coverage.txt",
        INTERMEDIATE / "rule_completed_checks/coverages_mapq/coverage_{id}.finished"
    threads: threads_fn("coverage")
    resources: walltime = walltime_fn("coverage"), mem_gb = mem_gb_fn("coverage")
    benchmark: BENCHMARKS / ("intermidiate_files_{id}_" + rulename)
    log: LOGS / ("intermidiate_files_{id}_" + rulename)
    shell:
        """
        samtools coverage -q 20  {input.bam_file:q} | awk '$6 > 0' >  {output[0]:q} 2> {log:q}
        touch {output[1]:q}
        """
