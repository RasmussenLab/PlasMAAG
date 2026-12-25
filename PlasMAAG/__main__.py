#!/usr/bin/env python3

import rich_click as click
from loguru import logger

from PlasMAAG.click_file_types import OneOrMoreSnakemakeArguments, WssFile
from PlasMAAG.command_line_runners import run_snakemake
from PlasMAAG.environment import validate_database
from PlasMAAG.richclick_options import CONTEXT_SETTINGS


@click.command(context_settings=CONTEXT_SETTINGS)
@click.option(
    "-r",
    "--reads",
    help="""\bWhite space separated file containing read pairs.
<Notice the header names are required to be: read1 and read2>
This file could look like:
```
read1                     read2
path/to/sample_1/read1    path/to/sample_1/read2
path/to/sample_2/read1    path/to/sample_2/read2
```
Passing in this file means that the pipeline will be run from the start, meaning it will also assemble the reads.

""",
    type=WssFile("read_file"),
)
@click.option(
    "-a",
    "--reads_and_assembly_dir",
    help="""\bWhite space separated file containing read pairs and paths to Spades output assembly directories.
<Notice the header names are required to be: read1, read2 and assembly_dir>
This file could look like:
```
read1                  read2                  assembly_dir
path/sample_1/read1    path/sample_1/read2    path/sample_1/Spades_dir
path/sample_2/read1    path/sample_2/read2    path/sample_2/Spades_dir
```
Passing in this file means that the pipeline will not assemble the reads but run everything after the assembly step.
        """,
    type=WssFile("read_assembly_dir"),
)
@click.option(
    "-c",
    "--reads_and_contigs",
    help="""\bWhite space separated file containing read pairs and paths to megahit assembled contigs.
<Notice the header names are required to be: read1, read2 and contigs>
This file could look like:
```
read1                  read2                  contigs
path/sample_1/read1    path/sample_1/read2    path/sample_1/final.contigs.fa
path/sample_2/read1    path/sample_2/read2    path/sample_2/final.contigs.fa
```
Passing in this file means that the pipeline will not assemble the reads but run everything after the assembly step.
        """,
    type=WssFile("read_contig"),
)
@click.option(
    "-t",
    "--threads",
    help="Number of threads to run the application with",
    type=click.IntRange(min=1),
)
@click.option(
    "-o",
    "--output",
    help="Output directory for the files produced by the pipeline",
    type=click.Path(file_okay=False, writable=True),
)
@click.option(
    "-d",
    "--genomad_db",
    help="Path to the genomad database, if it's already installed",
    type=click.Path(exists=True, file_okay=False),
)
@click.option(
    "-e",
    "--setup_env",
    help="Setup environment, this will be done automatically the first time the application is run",
    is_flag=True,
)
@click.option(
    "-n",
    "--dryrun",
    help="Run a snakemake dryrun for the specified files. Showing the parts of the pipeline which will be run ",
    is_flag=True,
)
@click.option(
    "-nn",
    "--cli_dryrun",
    help="Run a dryrun for the cli interface. Showing the commands which would be run from the cli interface",
    is_flag=True,
)
@click.option(
    "--no-conda",
    is_flag=True,
    help="Use tools already on PATH instead of creating per-rule Conda environments.",
)
@click.option(
    "-s",
    "--snakemake_arguments",
    type=OneOrMoreSnakemakeArguments(),
    help="String of white space seperated snakemake arguments. eg. PlasMAAG <options> --snakemake_arguments '-n -p'",
)
@click.option(
    "-v",
    "--vamb_arguments",
    help="Arguments to pass to vamb",
)
def main(
    setup_env,
    reads,
    threads,
    dryrun,
    reads_and_assembly_dir,
    output,
    cli_dryrun,
    snakemake_arguments,
    genomad_db,
    vamb_arguments,
    reads_and_contigs,
    no_conda,
):
    """
    \bPlasMAAG is a tool to recover plasmids and organisms from metagenomic samples.
    The first time running the program it will try to install the genomad database (~3.1 G) and required tools.
    For running the pipeline either the --reads, the --reads_and_assembly_dir or the --reads_and_contigs arguments are required.
    Additionally, the --output argument is required (which defines the output directory) and the --threads argument.
    For Quick Start please see the README: https://github.com/RasmussenLab/PlasMAAG
    """

    config = {}
    if genomad_db is not None:
        try:
            validate_database(genomad_db)
        except (ValueError, OSError) as exc:
            raise click.BadParameter(str(exc), param_hint="--genomad_db") from exc
        config["genomad_database"] = genomad_db

    if setup_env:
        if genomad_db is not None:
            logger.info("Using the supplied database at {}", genomad_db)
            return
        config["should_install_genomad"] = True
    else:
        if output is None or threads is None:
            raise click.UsageError("Both --output and --threads are required.")
        inputs = {
            "read_file": reads,
            "read_assembly_dir": reads_and_assembly_dir,
            "read_contig": reads_and_contigs,
        }
        selected = {key: value for key, value in inputs.items() if value is not None}
        if len(selected) != 1:
            raise click.UsageError(
                "Specify exactly one of --reads, --reads_and_assembly_dir or --reads_and_contigs."
            )
        config.update(selected)
        config["output_directory"] = output
        if vamb_arguments is not None:
            config["vamb_arguments"] = vamb_arguments

    run_snakemake(
        "snakefile_megahit.smk" if "read_contig" in config else "snakefile.smk",
        threads or 1,
        config,
        target="download_genomad_db" if setup_env else None,
        extra=snakemake_arguments or (),
        dryrun=dryrun,
        cli_dryrun=cli_dryrun,
        use_conda=not no_conda,
    )


if __name__ == "__main__":
    main()
