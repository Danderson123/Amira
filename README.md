# Amira

## Introduction

Amira is an AMR gene detection tool designed to work directly from bacterial long read sequences. Amira makes it easy to reliably identify the AMR genes in a bacterial sample, reduces the time taken to get meaningful results and allows more accurate detection of AMR genes than assembly.

## Overview

Amira leverages the full length of long read sequences to differentiate multi-copy genes by their local genomic context. This is done by first identifying the genes on each sequencing read and using the gene calls to construct a *de Bruijn* graph (DBG) in gene space. Following error correction, the reads containing different copies of multi-copy AMR genes can be clustered together based on their path in the graph, then assembled to obtain the nucleotide sequence.

## Prerequisites

Amira requires Python and three additional non-Python tools for optimal functionality:

- **Python >=3.11,<3.13**.
- **Poetry** to manage the Python dependencies.
- **Pandora >=0.12.0** to identify the genes on each sequencing read.
- **minimap2** for sequence alignment.
- **samtools** for processing alignments.
- **racon** for allele polishing. (The `racon=1.4.10` conda build for Intel macOS segfaults. If Amira prints `Error running racon`, install `racon=1.5.0` instead.)
- **Jellyfish** for cellular copy number estimation.

## Installation

Follow these steps to install Amira and its dependencies.

### With Singularity (preferred method)

Amira and its dependencies can be run through Singularity. A prebuilt singularity container can be found with each Release. Run this to build the container:

```bash
sudo singularity build amira.sif Singularity.def
```

You can then run amira with the command below. **NOTE: If you use the singularity container you do not need to specify the paths to any of the non-python dependencies. Amira will find them in the container automatically.**
```bash
singularity run amira.sif amira --help
```

### With Conda

Amira and all depdendencies, other than Pandora, can installed via conda by running the command below. **NOTE: Amira requires Pandora v0.12.0 and this cannot be installed via conda at this time. You will need to build Pandora from source and specify the path to the binary with `--pandora-path`, or run Amira through a container.**

```bash
conda install amira -c bioconda
```

You can then run amira with:
```bash
amira --help
```

### With PyPI

Amira can be installed from PyPI. **NOTE: You will need to install the non-Python dependencies separately if you opt for this method.**
```bash
pip install amira-amr
```
Amira can then be run with:
```bash
amira --help
```

### From source

#### Step 1: Clone the Amira Repository

Open a terminal and run the following command to clone the repository and navigate into it:
```bash
git clone https://github.com/Danderson123/Amira && cd Amira
```
#### Step 2: Install Poetry
Amira’s dependencies are managed with Poetry. Install Poetry by running:
```bash
pip install poetry
```
#### Step 3: Install Python Dependencies
Once Poetry is installed, use it to set up Amira’s python dependencies.
```bash
poetry install
```
You will need to install the non-Python dependencies separately if you opt for this method.

### Installing Non-Python Dependencies
Amira requires Pandora, minimap2, racon and Jellyfish. Follow the links below for instructions on building binaries for each tool. **The easiest way to run Pandora is through a binary that is precompiled for Linux, available from [here](https://github.com/iqbal-lab-org/pandora/releases/download/0.12.0-alpha.0/pandora-linux-precompiled-v0.12.0-alpha.0).**

- [Pandora installation guide](https://github.com/iqbal-lab-org/pandora?tab=readme-ov-file#installation)
- [minimap2 installation guide](https://github.com/lh3/minimap2)
- [samtools installation guide](https://www.htslib.org/download/)
- [racon installation guide](https://github.com/isovic/racon)
- [Jellyfish installation guide](https://github.com/gmarcais/Jellyfish)

After installation, make a note of the paths to these binaries as they will be required when running Amira.

## Pre-built species-specific panRGs
[Pandora](https://github.com/iqbal-lab-org/pandora) uses species-specific reference pan-genomes (panRGs) to identify species-specific context genes on each sequencing read (see above for instructions to install Pandora). Amira uses these genes to differentiate the occurrences of multi-copy AMR genes in different genomic contexts. If you are only interested in AMR gene presence or absence, a panRG from a different species can be used, but this is not validated and sensitivity is expected to drop the more distantly related the panRG species is to your sample. Amira finds AMR genes by their surrounding gene context, so reads from a species that shares little context with the panRG may not be detected. Use a panRG for the same (or a closely related) species wherever possible. 

Click the relevant link below to download a panRG to run Amira on your favorite bacterial species. If we do not currently support a species you are interested in then we are more than happy to build one, please let us know via a GitHub issue! You can also build a panRG for any species yourself with the [Amira panRG pipeline](https://github.com/Danderson123/Amira_panRG_pipeline).
* [*Escherichia coli*](https://figshare.com/ndownloader/files/54318899)
* [*Klebsiella pneumoniae*](https://figshare.com/ndownloader/files/53398349)
* [*Enterococcus faecium*](https://figshare.com/ndownloader/files/53395052)
* [*Staphylococcus aureus*](https://figshare.com/ndownloader/files/53577833)
* [*Streptococcus pneumoniae*](https://figshare.com/ndownloader/files/53577887)
* [*Legionella pneumophila*](https://figshare.com/ndownloader/files/72533614)
* [ESKAPE pathogens + *E. coli* and *Salmonella*](https://figshare.com/ndownloader/files/56861591)

**Note**: These panRGs can currently detect all acquired AMR genes in the [NCBI Bacterial Antimicrobial Resistance Reference Gene Database](https://www.ncbi.nlm.nih.gov/bioproject/313047) as of 21st August 2024.

## Running Amira on single-isolate reads

Once you have installed the Python dependencies and added Pandora, Racon, Minimap2 and Jellyfish to your `$PATH`, and downloaded the panRG for the bacterial species you interested in, Amira can be run with this command:

```bash
amira --reads <PATH TO READ FASTQ> --output <OUTPUT_DIR> --species <SPECIES> --panRG-path <PANRG PATH> --cores <CPUS>
```

### Mutations column

`amira_results.tsv` has a `Mutations` column listing how each polished allele differs from its closest reference allele. Positions are 1-based coordinates in that reference allele. Substitutions are written `<reference base><position><allele base>` (for example `A2064G`), insertions as `2060_2061insG` and deletions as `2060delA` or `2060_2062delACG`. The column is empty when the allele is identical to the reference, and when several references tie, one list per reference is given, separated by `/`.

The coordinates are those of the reference allele, so they can differ from the numbering used in the literature. For example, *E. coli* 23S rRNA position 2058 is position 2064 in the *L. pneumophila* Philadelphia-1 `rrl` reference. Differences from the reference include natural variation between strains, not only resistance mutations, so compare the positions you care about against a list of known resistance mutations. Insertions and deletions in homopolymers can be nanopore errors.

## Running Amira on assemblies

Amira can be run on assemblies using this command:
```bash
amira --assembly <PATH TO READ FASTA> --output <OUTPUT_DIR> --species <SPECIES> --panRG-path <PANRG PATH> --cores <CPUS>
```

## Running Amira in semi-metagenome mode (experimental)

Default Amira assumes that you are running on single-isolate read sets of high depth, like you would use for whole-genome assembly, and AMR genes with a low relative-read depth are filtered from the output. Amira includes an **experimental** `--meta` mode that turns off all filtering of AMR genes. This can be useful if you are expecting AMR genes to occur on a very small number of reads. This can be run with:

```bash
amira --reads <PATH TO READ FASTQ> --output <OUTPUT_DIR> --species <SPECIES> --panRG-path <PANRG PATH> --cores <CPUS> --meta
```

## For developers

Amira can also be run on the output of Pandora directly, or from JSON files listing the genes and gene positions on each sequencing read.

### Running with Pandora
After installing Pandora, you can call the genes on your sequencing reads using this command:
```bash
pandora map -t <THREADS> --min-gene-coverage-proportion 0.5 --max-covg 10000 -o pandora_map_output <PANRG PATH> <PATH TO READ FASTQ>
```
Amira can then be run directly on the output of Pandora using this command:
```bash
amira --pandoraSam pandora_map_output/*.sam --pandoraConsensus pandora_map_output/pandora.consensus.fq.gz --panRG-path <PANRG PATH> --reads <PATH TO READ FASTQ> --output amira_output --species <SPECIES> --minimum-length-proportion 0.5 --maximum-length-proportion 1.5 --cores <CPUS> --racon-path <PATH TO RACON BINARY> --minimap2-path <PATH TO MINIMAP2 BINARY> --samtools-path <PATH TO SAMTOOLS BINARY>
 ```

### Running from JSON
To run Amira from the JSON files, you can use this command:
```
amira --pandoraJSON <PATH TO GENE CALL JSON> --gene-positions <PATH TO GENE POSITION JSON> --pandoraConsensus <PATH TO PANDORA CONSENSUS FASTQ> --reads <PATH TO READ FASTQ> --output <OUTPUT DIRECTORY> --panRG-path <PANRG PATH> --species <SPECIES> --racon-path <PATH TO RACON BINARY> --minimap2-path <PATH TO MINIMAP2 BINARY> --cores <CPUS>
```

####  JSON example

Some example JSON data can be downloaded from [here](https://drive.google.com/drive/folders/1mQ8JmzVhFiNkgRy5_1iFQrqV2TLNnlQ4). Amira can then be run using this command:
```
amira --pandoraJSON test_data/gene_calls_with_gene_filtering.json --gene-positions test_data/gene_positions_with_gene_filtering.json --pandoraConsensus test_data/pandora.consensus.fq.gz --reads test_data/SRR23044220_1.fastq.gz --output amira_output --species Escherichia_coli --panRG-path . --racon-path <PATH TO RACON BINARY> --minimap2-path <PATH TO MINIMAP2 BINARY> --samtools-path <PATH TO SAMTOOLS BINARY> --debug --cores <CPUS>
```

### Additional options
For additional options and configurations, run:
```bash
amira --help
```
## Citation
If you use Amira, please cite the paper below. You can also print this with `amira --citation`.

```
@article{Anderson2026Amira,
	author = {Anderson, Daniel and Lima, Leandro and Le, Trieu and Judd, Louise and Wick, Ryan and Iqbal, Zamin},
	title = {Amira: detection of single and multi-copy antimicrobial resistance genes directly from long reads using gene-space de Bruijn graphs},
	journal = {Genome Biology},
	year = {2026},
	doi = {10.1186/s13059-026-04301-w},
	url = {https://doi.org/10.1186/s13059-026-04301-w}
}
```

## Contributing
If you’d like to contribute to Amira, please follow these steps:

1. Fork the repository.
2. Create a new branch for your feature or bugfix (git checkout -b feature-name).
3. Commit your changes (git commit -m "Description of feature").
4. Push to the branch (git push origin feature-name).
5. Submit a pull request.

## License
This project is licensed under the Apache License 2.0 License. See the LICENSE file for details.

## Contact
For questions, feedback, or issues, please open an issue on GitHub or contact [Daniel Anderson](<mailto:danp.anderson@outlook.com>).

## Additional Resources
* [Pandora Documentation](https://github.com/iqbal-lab-org/pandora/wiki/Usage)