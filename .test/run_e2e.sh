#!/usr/bin/env bash
# End-to-end test: runs the pipeline on the simulated reads in .test/data,
# once with UMIs off and once with UMIs on, and checks the outputs against
# .test/expected/truth.json (tests/e2e).
#
# usage: .test/run_e2e.sh WORKDIR [snakemake options]
#   e.g. .test/run_e2e.sh /tmp/rs-e2e --use-conda --conda-prefix ~/.rs-envs
#        .test/run_e2e.sh $SCRATCH/rs-e2e --use-envmodules        (Euler)
# Needs snakemake and pytest on PATH; or set SNAKEMAKE (e.g. "python -m
# snakemake") and E2E_PYTHON (the python that has pytest). Each run gets a
# fresh copy of the data and references in WORKDIR/<config>/, so the
# repository is not written to.
set -euo pipefail
SNAKEMAKE="${SNAKEMAKE:-snakemake}"
E2E_PYTHON="${E2E_PYTHON:-python}"

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[ $# -ge 1 ] || { echo "usage: $0 WORKDIR [snakemake options]" >&2; exit 2; }
mkdir -p "$1"
WORK="$(cd "$1" && pwd)"
shift

status=0
for cfg in config config_umi; do
  RUN="$WORK/$cfg"
  rm -rf "$RUN/out" "$RUN/data" "$RUN/references"
  mkdir -p "$RUN"
  cp -R "$REPO/.test/data" "$RUN/data"
  cp -R "$REPO/.test/references" "$RUN/references"
  umi=off; [ "$cfg" = config_umi ] && umi=on

  echo "=== [$cfg] snakemake"
  $SNAKEMAKE \
    --snakefile "$REPO/workflow/Snakefile" \
    --directory "$RUN" \
    --configfile "$REPO/.test/$cfg.yaml" \
    --config experimentfolder="$RUN/out" datafolder="$RUN/data" genomepath="$RUN/references" \
    --cores 2 --show-failed-logs \
    "$@"

  echo "=== [$cfg] status summary, as run_recordseq.sh writes it"
  mkdir -p "$RUN/out/slurm"
  "$E2E_PYTHON" "$REPO/workflow/scripts/aggregate_status.py" --experiment "$RUN/out" \
    --status-dir status --repo-root "$REPO" > "$RUN/out/slurm/aggregate_status_postrun.log" 2>&1

  echo "=== [$cfg] checking outputs"
  # pytest runs from the run folder: from the caller's folder, a file named
  # pytest.py there would be imported instead of pytest
  (cd "$RUN" && RECORDSEQ_E2E_OUT="$RUN/out" RECORDSEQ_E2E_DATA="$RUN/data" RECORDSEQ_E2E_UMI="$umi" \
    "$E2E_PYTHON" -m pytest -q -p no:cacheprovider "$REPO/tests/e2e") || status=1
done
exit $status
