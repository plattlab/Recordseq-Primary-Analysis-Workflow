# Primary Analysis Workflow

This repository provides a Snakemake-based primary analysis workflow for processing Record-seq sequencing data and generating count tables. It is part of the computational framework described in: **"An End-To-End Computational Framework for 'Record-seq' Transcriptional Recording Data"** (doi placeholder).

- Authors: Florian Hugi ([ORCID: 0009-0006-4840-0638](https://orcid.org/0009-0006-4840-0638)), Tanmay Tanna ([ORCID: 0000-0002-1150-0188](https://orcid.org/0000-0002-1150-0188))

## Table of Contents

1. [Framework Description](#framework-description)
2. [Configuration](#configuration)
3. [Setup & Usage](#setup--usage)
4. [Run Results and Diagnostics](#run-results-and-diagnostics)
5. [Sample Data](#sample-data)
6. [Record-seq Data Download](#record-seq-data-download)
7. [Citation](#citation)

## Framework Description

Record-seq enables the recording of transcriptional activity in bacterial populations. The technology utilizes an engineered Cas1-Cas2 acquisition complex from *Fusicatenibacter saccharivorans*, in which Cas1 is fused to a reverse transcriptase to capture intracellular RNA fragments. These fragments are integrated as spacers into CRISPR arrays on a recording plasmid, allowing for the reconstruction of past cellular transcriptional histories. Record-seq has been successfully applied to monitor microbial responses to dietary perturbations and inflammatory states within the mouse gut microbiome.

This workflow processes raw Record-seq FASTQ files through spacer extraction, alignment, and feature counting, producing count matrices suitable for downstream secondary analysis.

## Configuration

Clone this repository and navigate into it:

```bash
git clone https://github.com/plattlab/placeholder.git
cd placeholder
```

Alternatively, download the repository as a zip file (click "Code" → "Download Zip") and unzip it.

Open `config/config.yaml` and set the following options:

- `genome` — genome ID of your genome reference
- `plasmid` — plasmid ID
- `genomepath` — path to your genome directory
- `experimentfolder` — directory where results will be written
- `datafolder` — directory containing your `.fastq.gz` input files
- `genomefeature` — feature type to count in the genome GFF3 file
- `genomefeatureid` — feature ID (last GFF3 column) for genome counting
- `plasmidfeature` — feature type to count in the plasmid GFF3 files
- `plasmidfeatureid` — feature ID (last GFF3 column) for plasmid counting
- `min_read_length` - minimum read length to consider read for spacer extraction
- `max_read_length` - maximum read length to consider read for spacer extraction
- `dr1`, `dr2`, `drfull` — sequences of the direct repeats and the full repeat
- `librarybarcode` — library barcode sequence (set to `auto` for auto-detection)
- `umi` — UMI-based counting (`on` or `off`)
- `umilength` — length of the UMI sequence
- `max_expected_spacers_per_read` — maximum number of spacers per read
- `thresholds: min_raw_reads` — minimum reads in a FASTQ file to be considered valid
- `skip_deduplication` — deduplicate unique spacers before alignment (`true` or `false`)
- `count_spacer_occurence` — count occurrences of each unique spacer (`on` or `off`)
- `infofile` — generate per sample info file (`on` or `off`)
- `mergelanes` — merge sequencing lanes (`on` or `off`)
- `lane_pattern` — pattern in file names corresponding to lane information
- `multi_spacer_require_LBC` — reads with multiple spacer require LBC (`on` or `off`)
- `tu` — transcription unit (TU)-based analysis (`on` or `off`)
- `tu_version` — TU reference version: `V1`, `V2`
- `debug` — generate extended spacer files for debugging (`on` or `off`)


Your genome directory must contain subdirectories for each reference (genome and plasmids), with each subdirectory and its `.fasta` and `.gff3` files named after the reference.

**TU-based counting** is currently only implemented for *E. coli* U00096.3/NC000913.3. The TU definitions broadly follow EcoCyc nomenclature (https://ecocyc.org/ECOLI/new-image?object=Transcription-Units):

- `V1`: full TU list (a gene/operon with N promoters appears N times)
- `V2`: collapsed TU list (a gene/operon with N promoters appears once in its longest form)

**Note on multiple references:** If you need to treat multiple elements as a single genome or plasmid, merge them into a single FASTA with distinct headers and merge the corresponding GFF3 files. Create a merged reference directory alongside individual reference directories. Ensure that feature IDs are unique across merged references to avoid summed counts.

```fasta
>genome1
AATTGATAA...

>genome2
ATAAGAAGA...
```

It is good practice to use a fresh `config.yaml` per experiment — copy and rename the old file before editing.

## Setup & Usage

Install [Mambaforge](https://github.com/conda-forge/miniforge/releases) for your platform if Conda/Mamba is not already available. On Windows, the dependency `pywfa` is not natively supported — install [WSL with Ubuntu](https://learn.microsoft.com/en-us/windows/wsl/install) (`wsl --install -d Ubuntu` in PowerShell) and run all steps from the Ubuntu terminal; Windows drives are accessible at `/mnt/c/`.

Create and activate a Snakemake environment:

```bash
mamba create -n snakemake_env -c conda-forge -c bioconda python=3.11.6 snakemake=8.14.0
conda activate snakemake_env
```

Install the additional Python dependencies:

```bash
python -m pip install pywfa fuzzysearch pulp==2.7
```

Navigate to the repository directory and do a dry run to validate the config:

```bash
snakemake -np
```

Start the pipeline:

```bash
./run_recordseq.sh \
  --use-conda --conda-frontend mamba \
  --conda-prefix "/path/to/conda_envs_recordseq" \
  --cores 4 --keep-going -p
```

## Run Results and Diagnostics

After each run finishes, the pipeline writes outputs, status information, and diagnostic logs into your `experimentfolder`. The most important locations are:

- `outputs/` — final result files produced by the pipeline.
  - `spacers/`:
    - `all.fasta`: one entry per extracted spacer; headers indicate read identifier and position on the read.
    - `unique.fasta`: spacers collapsed by sequence identity.
    - `LBC.txt`: all library barcode sequences found with counts.
    - `multiple.fasta`: reads where multiple spacers were extracted.
    - `spacer_counts.tsv.gz`: unique extracted spacer sequences and their counts (only if `count_spacer_occurence` is on).
    - `aggregate/`: contains `spacer_counts_merged.tsv.gz` merging spacer count info across files (only if `count_spacer_occurence` is on).
  - `alignments/`: BAM/FASTA files for alignments to genome (`genomeBams/`, `genomeFastas/`) and plasmids (`plasmidBams/`, `plasmidFastas/`), plus merged files (`mergedBams/`, `mergedSams/`).
  - `countsMatrices/`: main feature count outputs.
    - **`genomeCounts.txt`** (or **`genomeCounts_TU.txt`** with TU option): main count matrices.
    - `contaminationStats.txt` (if `checkcontamination` is on): contamination sequence occurrence counts and percentages.
    - `genomeCounts.txt.summary`: read assignment statistics.
    - Per-plasmid count and summary files.
    - **`summaryStats.txt`**: per-file statistics (reads, reads without LBC, extracted/unique/multiple spacers, spacers aligned to genome/plasmid).
- `outputs_umi/` (if `umi` is on) — equivalent to `outputs/` but containing UMI-deduplicated data.
- `intermediates/` — intermediate FASTQ/FASTA files from trimming and conversion steps.
- `status/` — per-sample status TSVs and overall run summaries.

Within `status/` you will always find:

- `status/diagnosis_summary.txt` — human-readable run overview.
- `status/diagnosis_summary.csv` — same content in tabular format.
- `status/run_success.txt` — present when everything finished without blocking problems.
- `status/run_failed.txt` — present when blocking problems were detected.

### How to read the summary

- **Successful run:** The top line shows "RUN STATUS: SUCCESS", with counts of samples that are OK or have only notes.
- **Hard failures (blocking):** Problems that prevent results for a step or sample (e.g. unreadable input). These appear under "COMMON STEPS — HARD FAILURES" (all samples) or "PER-SAMPLE — HARD FAILURES" (specific samples). When hard failures are present, `run_failed.txt` is created.
- **Soft notes (non-blocking):** Warnings that don't stop the run (e.g. "low reads" for negative controls). Outputs may still be produced for these samples.

### Fixing issues and re-running

Update your inputs or configuration as needed, then re-run the pipeline command. Only the necessary steps will execute, and the summary files will be regenerated at the end.

### Detailed logs

- Rule logs in `experimentfolder/slurm/`: grouped by rule (and often by sample). Open the log for the rule mentioned in the summary.
- Snakemake job logs in `[repo-directory]/.snakemake/`: per-job logs organized by rule.

## Sample Data

Example Record-seq sequencing data to test the pipeline with can be downloaded from:

> **[Record-seq Sample Data](https://placeholder-link.example.com)** *(doi placeholder)*

Download and extract the archive, set `datafolder` in `config/config.yaml` to the extracted directory, and follow the configuration and run instructions above.

## Record-seq Data Download

### Step 1 — Download FASTQs

Use `fasterq-dump` from [SRA Tools](https://github.com/ncbi/sra-tools) to download all samples:

```bash
fasterq-dump SRR18364655 SRR18364656 SRR18364657 SRR18364658 SRR18364659 SRR18364660 SRR18364661 SRR18364663 SRR18364664 SRR18364665 SRR18364666 SRR18364667 SRR18364668 SRR18364669 SRR18364670 --outdir fastqs/ && gzip fastqs/*.fastq
```

This downloads all 15 samples and compresses them into `.fastq.gz` files in the `fastqs/` directory.

---

### Step 2 — Create metadata file

```bash
printf "sample\tgroup\nSRR18364655\tFat\nSRR18364656\tFat\nSRR18364657\tFat\nSRR18364658\tFat\nSRR18364659\tFat\nSRR18364660\tStarch\nSRR18364661\tStarch\nSRR18364663\tStarch\nSRR18364664\tStarch\nSRR18364665\tStarch\nSRR18364666\tChow\nSRR18364667\tChow\nSRR18364668\tChow\nSRR18364669\tChow\nSRR18364670\tChow\n" > metadata.txt
```

This creates a tab-separated `metadata.txt` with sample IDs and their diet group assignments (Fat, Starch, or Chow).

Users can download the full dataset from the Science paper from SRA (study accession `SRP364805`) in a similar way if desired.

## Citation

Please cite the following publication when using this workflow:

> **"An End-To-End Computational Framework for 'Record-seq' Transcriptional Recording Data"**
> *Journal placeholder*
> doi placeholder
