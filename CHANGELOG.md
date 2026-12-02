# Changelog

## v1.0.1 (2026-12-02)

Bug fixes on top of the version published in Bioinformatics
([doi:10.1093/bioinformatics/btag479](https://doi.org/10.1093/bioinformatics/btag479)),
plus pinned software and automated tests. No new analysis features.

### Results that change

- **Genome and plasmid count matrices (`genomeCounts.txt`, `genomeCounts_TU.txt`,
  plasmid matrices, `totalCounts`/`summaryStats` genome and plasmid counts).**
  Deduplication kept one alignment per start coordinate and length, ignoring the
  contig and the strand. A spacer and its reverse complement at the same
  position (the same stretch of DNA acquired in both orientations) counted
  once, and so did a genome and a plasmid spacer starting at the same
  coordinate (genome positions below the plasmid length). Which one survived
  depended on bowtie2's thread order. Counts in these cases go up and are now
  reproducible between runs. On two runs of the example dataset (SRR18364655,
  SRR18364656), about 1% more aligned spacers are kept, almost all of them
  opposite-strand pairs; single genes gain up to 12%. Only runs with
  `umi: "off"` and `skip_deduplication: false` (the defaults) were affected.
- **`spacer_counts.tsv.gz` and `spacer_counts.merged.tsv.gz`**: `n_reads` /
  `total_reads` were exactly twice the true count. They are halved now.
- **`summaryStats.txt`, `multiSequenceReads`**: counted every read containing a
  full repeat and counted reads with two spacers twice; it now counts reads
  with more than one extracted spacer.
- **UMI mode, plasmid matrices in `outputs_umi/`**: each sample's BAM was passed
  to featureCounts once per sample, giving repeated columns.
- **`genomeFastas/`, `plasmidFastas/` and the genome/plasmid counts in
  `totalCounts.txt` / `summaryStats.txt`** could miss a spacer: two spacers
  from the same read share that read's name, and `samtools fasta` writes only
  one of two neighbouring records with the same name. The FASTAs are now
  written from the BAMs record by record. The count matrices were not
  affected.
- **Columns of all count matrices** are the run's samples in sorted order.
  Before, every BAM in the folder was counted, including samples no longer in
  `datafolder` and leftovers of crashed runs.

### Fixed: samples that went missing or failed silently

- A step whose tool failed was recorded as successful when its output file
  existed (trimming, FASTQ→FASTA, extraction, spacer counts and their merge;
  the alignment step in f43b0d90). These steps now fail.
- Alignment: contig names containing "(" broke the BAM splitting (a1e0ab19).
- Lane merging grouped `S1_L001` with `S10_L001`, concatenated R1 with R2,
  deleted the original lane files and ran even on `snakemake -n`. It is now a
  rule that writes to `intermediates/mergedFastqs/` and never changes
  `datafolder`.
- A sample without spacers (e.g. a negative control) had no
  `spacer_counts.tsv.gz`, which blocked `spacer_counts_merge` and with it every
  alignment; in UMI mode its missing `umi.fasta` failed the extraction step.
- UMI mode: each alignment job moved every sample's UMI files
  (`mv outputs/spacers/*umi*`), racing the other jobs and forcing all
  extractions to rerun next time. Each job now copies only its own files.
- Config values: `skip_deduplication: "false"` meant true; unquoted `off`
  behaved like "on" for `multi_spacer_require_LBC`; a `min_read_length` that is
  not a multiple of 10 crashed the extractor. On/off options are now checked.
- Plasmid references were matched by prefix (`pFS_045` could pick `pFS_0453`).
- `bowtie2-build` errors were ignored.
- Counting skipped, without a message, every feature that lacks the attribute
  named in `genomefeatureid` / `plasmidfeatureid`, e.g. plasmid GFFs exported
  from Geneious with `Name=` but no `gene=`. Such features now take it from
  `Name`, `gene`, `locus_tag` or `ID`, in a copy of the GFF in
  `intermediates/gff/`; the reference files are not changed. (Idea and first
  version: Alexander Klotz.)
- `spacer_counts_merge` asked Slurm for 2 GB and 15 minutes, too little to merge
  the counts of many samples; it now asks for 32 GB and 24 hours (Alexander Klotz).
- The run summary that `run_recordseq.sh` writes (`status/diagnosis_summary.txt`)
  took the run's samples from a `fastqs/` folder inside `experimentfolder`.
  With `datafolder` anywhere else it listed no samples (`Samples: 0`), so a
  failed sample went unreported; merged lanes were missed too. It now reads
  the run's sample list, `intermediates/samples.txt`.

### Changed

- Spacer extraction is about 4.5 times faster (Alexander Klotz): a record type
  was created anew for every read, and the full repeat is now found with a
  plain string search. On the example data, 5.7 million reads take 2.6 instead
  of 12 minutes, and the output is byte-identical.
- `infofile` and `debug` had no effect (the extractor compared a boolean with
  "on"). They work now. Because `debug: "on"` writes large files, the shipped
  configs now default to `debug: "off"`; this also stops the unmapped-spacer
  SAMs, which `debug` already controlled.
- `umiStats.txt` is written to `outputs/spacers/` next to `summaryStats.txt`.
- Software versions are pinned (see README, "Software versions"), pywfa to
  0.5.1. pywfa is only needed by the extractor environment.

### Added

- Unit tests (`tests/unit`) and an end-to-end test on simulated reads
  (`.test/`, `tests/e2e`), run by GitHub Actions on every push and pull request.

### Removed

- Unused files: `workflow/scripts/featurecounts copy.py`,
  `workflow/scripts/bowtie_alignment_exact.py`, `workflow/envs/aggregate.yml`;
  the unused `fuzzysearch` and `pigz` dependencies.
