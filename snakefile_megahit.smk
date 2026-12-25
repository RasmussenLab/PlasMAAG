# Backwards-compatible entry point. The main workflow selects the MEGAHIT
# inputs and graph dependencies when read_contig is supplied.
include: "snakefile.smk"
workflow.default_target = "all"
