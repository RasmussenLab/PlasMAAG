
# PlasMAAG 

PlasMAAG is a tool to recover **plasmids** and **organisms** from **metagenomic** samples, offering state-of-the-art plasmid reconstruction.
* On synthetic benchmark datasets, PlasMAAG reconstructs **50-121%** more near-complete confident plasmids than competing methods.
* On hospital sewage samples, PlasMAAG outperforms all other methods, reconstructing **33%** more plasmid sequences.
  
From FASTQ read files the tool will output:
* FASTA files of the most likely plasmids found in the reads (For genomes these are refered to as MAG's).
* FASTA files of the most likely genomes found in the reads (Normally refered to as MAG's).  

_If you don't want PlasMAAG to assemble the reads, you can also pass in the paths to the asssemblies._

See the paper in Nature Biotechnology for more information: ["Accurate plasmid reconstruction from metagenomics data using assembly-alignment graphs and contrastive learning"](https://www.nature.com/articles/s41587-026-03005-7)


## Quick Start :rocket:
Clone the repository and install the package using conda (Installation on a machine with 8 threads and 32GB of RAM usually takes around 12 minutes + 15 minutes to download geNomad database): 
```
git clone https://github.com/RasmussenLab/PlasMAAG
conda env create -n PlasMAAG --file=PlasMAAG/envs/PlasMAAG.yaml
```
:heavy_exclamation_mark: PlasMAAG does only support Linux.  
  
To use the program activate the conda environment
```
conda activate PlasMAAG
```
To run the entire pipeline including assembly pass in a whitespace separated file containing the reads:
```
PlasMAAG --reads <read_file>  --output <output_directory> --threads <number_of_threads_to_use>
```
The <read_file> could look like:

``` 
read1                          read2
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2
```
:heavy_exclamation_mark: Notice the header names are required to be: read1 and read2  

To dry run the pipeline before pass in the --dryrun flag

To run the pipeline from already assembled reads with metaSPAdes pass in a whitespace separated file containing the reads and the path to the spades assembly directories for each read pair.
```
PlasMAAG --reads_and_assembly_dir <reads_and_assembly_dir>  --output <output_directory> --threads <number_of_threads_to_use>
```
The `reads_and_assembly_dir` file could look like:
``` 
read1                          read2                         assembly_dir                                           
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2   path/sample_1/Spades_output  
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2   path/sample_2/Spades_output          
```
 :heavy_exclamation_mark: Notice the header names are required to be: read1, read2 and assembly_dir  

The path to the SPAdes output directory (under the assembly_dir column in the above example) must contain the following 3 files which Spades produces: 
| Description                         | File Name from Spades                               |
|:------------------------------------|:----------------------------------------|
| The assembled contigs               | `contigs.fasta`                         |
| The simplified assembly graphs      | `assembly_graph_after_simplification.gfa` |
| A metadata file                     | `contigs.paths`                         |

:speaker: PlasMAAG now works with MEGAHIT output!!
To run the pipeline from already assembled reads using MEGAHIT, provide a whitespace‑separated file containing the paths to read1, read2, and the MEGAHIT contigs file for each sample.
```
PlasMAAG --reads_and_contigs <reads_and_contigs> --output <output_directory> --threads <number_of_threads_to_use>
```
The `reads_and_contigs` file could look like:
``` 
read1                          read2                         contigs                                           
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2   path/sample_1/MEGAHIT_output/final.contigs.fa  
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2   path/sample_2/MEGAHIT_output/final.contigs.fa          
```
 :heavy_exclamation_mark: Notice the header names are required to be: read1, read2 and contigs  

To update an existing environment after pulling changes, run the following from
the repository root. The environment file pins Snakemake 9.27.2.

```bash
conda env update -n PlasMAAG --file envs/PlasMAAG.yaml
conda activate PlasMAAG
```

If you would like to run PlasMAAG with the output of another assembler, please open an issue, we are happy to look into it!

To see all options for the program run `PlasMAAG --help`

If interested in executing a testrun of PlasMAAG, please check the section ["Running the tool on test data
"](#Running-the-tool-on-test-data) or the Zenodo entry [here](https://zenodo.org/records/17953597), which should take less than 10 minutes on a computer with 8 threads and 32GB of RAM. 

We also created a [page](https://github.com/RasmussenLab/PlasMAAG/blob/main/reproducibility.md) with instructions to reproduce some of the main results from PlasMAAG publication.

## Previewing and resuming runs

Use one input mode and a positive thread count. Paths in the sample table
are relative to the directory where you launch PlasMAAG. Put double quotes
around paths containing whitespace or a literal `#`. Keep the header
and sample order stable. The sample IDs are derived from the row numbers.

- Add `-nn` (`--cli_dryrun`) to validate the table and print the command without starting Snakemake.
- Add `-n` (`--dryrun`) to inspect the job plan without downloading the database or creating Conda environments. The exact list of chunk pairs becomes available after chunking.
- Use `--no-conda` for execution only if all the external tools and Python dependencies are already on your PATH or in the active environment.
- Add `-s '--keep-going'` to let independent jobs finish when a job fails. The command still returns a nonzero exit status.

After a failure, **rerun the original command from the same working directory**
with the same `--output`. Keep both `.snakemake/` in the working directory and
`intermidiate_files/` in the output directory. The spelling is retained for
compatibility. Snakemake locks the working directory against conflicting jobs
and retries incomplete products. An upgrade that changes rules or dependencies
can cause a one-time rebuild. Use `-n` to inspect the plan first.

Completed chunk pairs can be reused independently. Vamb stores composition and
abundance separately, so training can restart using both files. An interrupted
multi-batch abundance calculation also keeps completed batches until it succeeds.
Training restarts from the first epoch. geNomad keeps its own intermediate files
for retries, which uses extra disk space. A change of database forces a restart
of that step.

With the supplied Snakemake 9 environment, the wrapper sets
`--max-checksum-file-size 0` to skip content checksums for nonempty local input
files. Snakemake still checks file timestamps, input paths, parameters, rule code
and software environments. Preserve accurate modification times when updating
inputs. Touching a file can trigger a rebuild even if its contents are identical.
To allow small-file checksums, pass `-s '--max-checksum-file-size 1MB'`.
Snakemake 8.27.1 uses its built-in checksum policy. Vamb's reference name
checks remain enabled by default.

## Output files

The output directory contains the following files and directories.

```text
<output_directory>/
├── benchmark/
├── intermidiate_files/
├── log/
└── results/
    ├── candidate_plasmids/
    ├── candidate_genomes/
    ├── candidate_virus/
    ├── candidate_plasmids.tsv
    ├── candidate_genomes.tsv
    ├── candidate_virus.tsv
    ├── plasmid_scores.tsv
    └── virus_genomes_scores.tsv
```

Keep personal files outside the generated candidate directories. Snakemake
can replace those directories when regenerating results.

The `candidate_plasmids.tsv`, `candidate_genomes.tsv` and `candidate_virus.tsv` files are formatted as:
````
clustername     contigname
nneighs_1051    Ssample0CNODE_198_length_19708_cov_59.381163
nneighs_1051    Ssample1CNODE_2317_length_2483_cov_58.855437
````
Here the sample names in the contignames (eg `sample0` in `Ssample0CNODE_198_length_19708_cov_59.381163`) refer to the order the reads were passed to the program. See example below:
``` 
read1                          read2
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2  <-- Contigs from these reads would be called sample0
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2  <-- Contigs from these reads would be called sample1
```

The *log* directory contains the output from the various rules called in the snakemake pipeline.
So for example `< output directory > /log/intermidiate_files_run_contrastive_VAE` would contain the log produced by running the `contrastive_VAE` rule in snakemake. 
 
The *intermidiate_files* directory contains the intermidiate files from the pipeline. 

## Running the tool on test data
Start of by setting up the tool:
```
git clone https://github.com/RasmussenLab/PlasMAAG
conda env create -n PlasMAAG --file=PlasMAAG/envs/PlasMAAG.yaml
conda activate PlasMAAG
```
Then download the test data
```
wget -O input_data.tar.gz https://zenodo.org/records/17953597/files/input_data.tar.gz?download=1
tar -xvf input_data.tar.gz
```
Lastly run PlasMAAG.  
_Here we pass in additional options to the VAE part of PlasMAAG (using <`--vamb_arguments`), to have the tool work on the extremly small test dataset._
```
cd input_data
PlasMAAG --reads_and_assembly_dir read_and_assembly_file.txt --output test_run_PlasMAAG --threads 8 --vamb_arguments '-o C -e 200 -q 25 75 150 --seed 1'
```
Once the workflow finishes, several files and folders will be generated within the test_run_PlasMAAG directory. The final output files of the pipeline can be found in the the test_run_PlasMAAG/results directory, containing:
```
candidate_plasmids.tsv # The candidate plasmids
candidate_genomes.tsv # The candidate chromosomes
candidate_virus.tsv # The candidate viruses
candidate_plasmids # Directory with the candidate plasmids fasta files
candidate_genomes # Directory with the candidate chromosomes fasta files
candidate_virus # Directory with the candidate virus fasta files
plasmid_scores.tsv # The aggregated scores for each plasmid cluster
virus_genomes_scores.tsv # The aggregated scores for each organism and virus cluster
```

## Advanced
### Using an already downloaded geNomad database
Use `--genomad_db <path>` (or `-d <path>`) for the directory containing
the nonempty `genomad_db` and `version.txt` files. PlasMAAG checks their
presence and size. The standard installation downloads a missing database
automatically to `genomad_db/genomad_db/` in the checkout. For a wheel install
the default is `$XDG_CACHE_HOME/PlasMAAG/genomad_db/`, with `~/.cache` as the
default cache root. Use `PlasMAAG --setup_env` to install it ahead of time.
Rule-specific Conda environments are created as needed.

### Resources 

The pipeline can be configurated in: ``` config/config.yaml ```
Here, the resources for each rule can be configurated as follows
```
spades:
  walltime: "15-00:00:00"
  threads: 16
  mem_gb: 60
```
if no resources are configurated for a rule the defaults will be used which are also defined in: ``` config/config.yaml ```  as
```
default_walltime: "48:00:00"
default_threads: 16
default_mem_gb: 50
```
If these exceed the resources available they will be scaled down to match the hardware available. 

### Running using snakemake CLI directly 
Use `snakefile.smk` for all three input modes. The previous
`snakefile_megahit.smk` entry point is also supported. To match the wrapper's
restart and checksum settings with Snakemake 9.27.2, add
`--rerun-incomplete --max-checksum-file-size 0` before `--config`.

The standalone mapping Snakefile `snakefile_map_reads_to_contigs.smk` takes
`contigs_file=<reference_path>` alongside `read_file` and `output_directory`.
Use a separate output directory for this workflow. Its coverage-only companion
uses the sample table and existing sorted BAMs. The standalone
`snakefile_shir.smk` takes `protein_file=<input_path>` and optionally
`fasta36=<executable_path>`. It looks for `fasta36` on PATH by default.

For using snakemake refer to the snakemake documentation: <https://snakemake.readthedocs.io/en/stable/>

#### Running from Reads using snakemake directly
To run the entire pipeline including assembly pass in a whitespace separated file containing the reads to snakemake using to the config flag in the snakemake CLI:
```
snakemake --use-conda --cores <number_of_cores> --snakefile <path_to_snakefile> --config read_file=<read_file> output_directory=<output_directory>
```
The <read_file> could look like:

``` 
read1                          read2
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2
```
:heavy_exclamation_mark: Notice the header names are required to be: read1 and read2  

#### Running from assembled reads using snakemake directly
To run the pipeline from allready assembled reads pass in a whitespace separated file containing the reads and the path to the spades assembly directories for each read pair to the config flag in snakemake.
```
snakemake --use-conda --cores <number_of_cores> --snakefile <path_to_snakefile> --config read_assembly_dir=<reads_and_assembly_dir_file>  output_directory=<output_directory>
```

The reads_and_assembly_dir_file could look like:
``` 
read1                          read2                         assembly_dir                                           
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2   path/sample_1/Spades_output  
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2   path/sample_2/Spades_output          
```
 :heavy_exclamation_mark: Notice the header names are required to be: read1, read2 and assembly_dir  

This assembly_dir directory filepath must contain the following 3 files which Spades produces: 
| Description                         | File Name from Spades                               |
|:------------------------------------|:----------------------------------------|
| The assembled contigs               | `contigs.fasta`                         |
| The simplified assembly graphs      | `assembly_graph_after_simplification.gfa` |
| A metadata file                     | `contigs.paths`                         |

#### Running from MEGAHIT assembled reads using snakemake directly
To run the pipeline from already assembled reads with MEGAHIT pass in a whitespace separated file containing the reads and the path to the contigs assembled for each read pair to the config flag in snakemake.
```
snakemake --use-conda --cores <number_of_cores> --snakefile <path_to_snakefile> --config read_contig=<reads_and_contigs_file>  output_directory=<output_directory>
```

The `reads_and_contigs_file` file could look like:
``` 
read1                          read2                         contigs                                           
im/a/path/to/sample_1/read1    im/a/path/to/sample_1/read2   path/sample_1/MEGAHIT_output/final.contigs.fa  
im/a/path/to/sample_2/read1    im/a/path/to/sample_2/read2   path/sample_2/MEGAHIT_output/final.contigs.fa          
```
 :heavy_exclamation_mark: Notice the header names are required to be: read1, read2 and contigs

### Running on a cluster with snakemake submiting jobs 
For running PlasMAAG on a cluster with snakemake submiting jobs see the documentation for snakemake [here](https://snakemake.readthedocs.io/en/v7.19.1/executing/cluster.html)  
An example is provided below for reference using slurm running PlasMAAG from reads:
Start off by installing the cluster-generic executor plugin for snakemake
```
pip install snakemake-executor-plugin-cluster-generic
```
Then run the PlasMAAG snakemake pipeline:
```
snakemake --use-conda --snakefile <path_to_snakefile> --config read_assembly_dir=<reads_and_assembly_dir_file> output_directory=<output_directory> \
  --jobs 2 --max-jobs-per-second 5 --max-status-checks-per-second 5 --latency-wait 60 \
  --executor cluster-generic --cluster-generic-submit-cmd 'sbatch --job-name {rule} --time={resources.walltime} --cpus-per-task {threads} --mem {resources.mem_gb}G'
```
#### Resources for the different snakemake rules when using snakemake directly
To define resources for the specific snakemake rules edit the `config/config.yaml` file
For more information see the ["Resources" section](#Resources).

#### Using an allready downloaded geNomad database 
To use an allready downloaded database, pass in a path to the genomad database using the config flag
```
snakemake <arguments> --config genomad_database=<path_to_genomad_database>
```

