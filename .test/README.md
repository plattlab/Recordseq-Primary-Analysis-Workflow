# Test data

Used by the end-to-end test (`run_e2e.sh`) and by CI (`.github/workflows/tests.yml`).

- `references/`: the first 50,000 bp of *E. coli* K-12 MG1655 (U00096.3) with
  the gene and V2 TU annotations of that region, and the full pFS_0453
  plasmid, all taken from the references of the published pipeline. In the
  plasmid GFF the KanR gene has `Name=Kan` but no `gene=` on purpose: the
  pipeline must count it as `Kan` (featureCounts alone would skip it).
- `data/`: simulated reads written by `simulate.py` (fixed seed; rerunning it
  gives the same files). Read layout as in the published example data
  SRR18364655: stagger, end of a repeat, new spacer, start of the next repeat,
  LBC, UMI, adapter. Samples S1 and S10 are split over two lanes, S3 is one
  file, NC is a negative control without spacers. Each spacer sample also
  contains the cases that broke the pipeline before (same start on genome and
  plasmid, both strands, mismatch variants, mismatches in the repeats, reads
  with two spacers, PCR duplicates, reads without LBC). See the docstring of
  `simulate.py`.
- `expected/truth.json`: every simulated spacer with its position and read
  counts. `tests/e2e` derives the expected tables from it and the GFFs.
- `config.yaml` / `config_umi.yaml`: the two test runs (UMIs off / on).
- `environment.yml`: Snakemake and pytest for running the test.

The simulation is not meant to model Record-seq biology; it only checks that
the pipeline counts what it is given.

## Running it

```bash
mamba env create -n recordseq-test -f .test/environment.yml
conda activate recordseq-test
python -m pytest -q tests/unit                      # extractor tests need pywfa==0.5.1
.test/run_e2e.sh /tmp/recordseq-e2e --use-conda --conda-frontend conda
```

On Euler, with the modules the pipeline uses in production instead of conda
(Snakemake and pytest from the module Python and `~/.local`, as in the README):

```bash
module load stack/2024-06 gcc/12.2.0 python/3.11.6
SNAKEMAKE="python -m snakemake" .test/run_e2e.sh $SCRATCH/recordseq-e2e --use-envmodules
```

With `--use-conda` on Euler, `export PYTHONNOUSERSITE=1` first, so that
`pip install --user` packages do not leak into the conda environments.

On Apple Silicon, create the conda envs as Intel builds (bowtie2 2.5.1,
samtools 1.17 and subread 2.0.6 have no arm64 builds):
`CONDA_SUBDIR=osx-64 .test/run_e2e.sh ...`.
