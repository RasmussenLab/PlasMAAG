"""Shared inputs and resource defaults for the read-based workflows."""

import shlex
from pathlib import Path

from snakemake.settings.types import DeploymentMethod
from PlasMAAG.samples import HEADERS, iter_samples

THIS_FILE_DIR = Path(workflow.basedir)
configfile: THIS_FILE_DIR / "config/config.yaml"
SRC_DIR = THIS_FILE_DIR / "files_used_in_snakemake_workflow"

def rule_env(name):
    # Snakemake 8 can try to run "conda info" while reporting a failed job
    # even if Conda was disabled, preventing the scheduler from exiting.
    if DeploymentMethod.CONDA in workflow.deployment_settings.deployment_method:
        return THIS_FILE_DIR / "envs" / name
    return None

# Snakemake creates parents of declared outputs/logs when a job runs.
OUTDIR = Path(config.get("output_directory") or ".")
INTERMEDIATE = OUTDIR / "intermidiate_files"
MAPPING = INTERMEDIATE / "assembly_mapping_output"
CHECKS = INTERMEDIATE / "rule_completed_checks"
VAE = INTERMEDIATE / "contrastive_VAE"
RESULTS = OUTDIR / "results"
LOGS = Path(config.get("log", OUTDIR / "log"))
BENCHMARKS = Path(config.get("benchmark", OUTDIR / "benchmark"))

# Default resources used
default_walltime = config.get("default_walltime", "48:00:00")
default_threads = config.get("default_threads", 16)
default_mem_gb = config.get("default_mem_gb", 50)

# Minimum contig length used
MIN_CONTIG_LEN = int(config.get("min_contig_len", 2000))

# Pass Vamb options as arguments, not as an interpolated shell command.
PLAMB_PARAMS = shlex.split(config.get("vamb_arguments", config.get("plamb_params", "-o C")) or "")
PLAMB_PRELOAD = config.get("plamb_preload", "")
CUDA = str(config.get("cuda", False)).lower() == "true"

# Installation has no sample dependencies. Preserve the IDs of existing runs.
modes = [key for key in HEADERS if config.get(key) is not None]
if config.get("should_install_genomad"):
    samples = {}
elif len(modes) == 1:
    mode = modes[0]
    prefix = "sample" if mode == "read_file" else ""
    samples = {
        f"{prefix}{number}": row
        for number, row in enumerate(iter_samples(config[mode], HEADERS[mode]))
    }
else:
    raise WorkflowError("Specify exactly one of read_file, read_assembly_dir or read_contig.")

SORTED_BAMS = expand(MAPPING / "mapped_sorted/{id}.bam.sort", id=list(samples))

def read_fw(wildcards):
    return samples[wildcards.id]["read1"]

def read_rv(wildcards):
    return samples[wildcards.id]["read2"]

def threads_fn(name):
    return config.get(name, {}).get("threads", default_threads)

def walltime_fn(name):
    return config.get(name, {}).get("walltime", default_walltime)

def mem_gb_fn(name):
    return config.get(name, {}).get("mem_gb", default_mem_gb)
