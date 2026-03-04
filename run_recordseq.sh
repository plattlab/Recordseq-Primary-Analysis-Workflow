#!/usr/bin/env bash
set -euo pipefail

# Resolve repo root
repo_root="$(pwd)"

# Parse CLI: detect --configfile to know which config to read; pass all args to Snakemake unchanged
CFG_OVERRIDE=""
for (( i=1; i<=$#; i++ )); do
  arg="${!i}"
  if [[ "$arg" == "--configfile" ]]; then
    next=$(( i + 1 ))
    CFG_OVERRIDE="${!next:-}"
    break
  elif [[ "$arg" == --configfile=* ]]; then
    CFG_OVERRIDE="${arg#--configfile=}"
    break
  fi
done
SNKM_ARGS=("$@")

# Sanity checks
if [[ -n "$CFG_OVERRIDE" ]]; then
  [[ -f "$CFG_OVERRIDE" ]] || { echo "[wrapper] --configfile not found: $CFG_OVERRIDE" >&2; exit 2; }
  ACTIVE_CFG="$CFG_OVERRIDE"
else
  [[ -f "$repo_root/config/config.yaml" ]] || { echo "[wrapper] config not found at $repo_root/config/config.yaml" >&2; exit 2; }
  ACTIVE_CFG="$repo_root/config/config.yaml"
fi
[[ -f "$repo_root/workflow/scripts/aggregate_status.py" ]] || { echo "[wrapper] aggregator not found" >&2; exit 2; }

# Determine EXP from the active config
EXP="$(python - "$ACTIVE_CFG" <<'PY'
import os, sys, re, io
cfg = sys.argv[1]
with io.open(cfg, "r", encoding="utf-8") as f:
    for line in f:
        if re.match(r'^\s*experimentfolder\s*:', line):
            line = line.split('#', 1)[0]
            val = line.split(':', 1)[1].strip()
            if (val.startswith("'") and val.endswith("'")) or (val.startswith('"') and val.endswith('"')):
                val = val[1:-1].strip()
            print(os.path.abspath(val))
            break
    else:
        raise SystemExit("experimentfolder not found in " + cfg)
PY
)"

mkdir -p "$EXP/status" "$EXP/slurm"

# Paths
STATUS_DIR="$EXP/status"
SUMMARY_TXT="$STATUS_DIR/diagnosis_summary.txt"
SUMMARY_CSV="$STATUS_DIR/diagnosis_summary.csv"
FAILED_SENTINEL="$EXP/run_failed.txt"
TIMEOUT_FLAG="$EXP/.timed_out"

# Airbag (reserve space to always write summaries)
AIRBAG_MB="${AIRBAG_MB:-200}"
AIRBAG_FILE="$EXP/.quota_airbag.bin"

START_TS="$(date +%s)"

# Cleanup on exit
on_exit() {
  rm -f "$AIRBAG_FILE" 2>/dev/null || true
}
trap on_exit EXIT

echo "[wrapper] repo_root=$repo_root"
echo "[wrapper] EXPERIMENT=$EXP"
echo "[wrapper] creating airbag ${AIRBAG_MB} MB at $AIRBAG_FILE"
dd if=/dev/zero of="$AIRBAG_FILE" bs=1M count="$AIRBAG_MB" status=none oflag=direct 2>/dev/null || \
  echo "[wrapper] airbag creation failed (filesystem already tight) — continuing"

echo "[wrapper] starting snakemake"
set +e
snakemake --directory "$repo_root" "${SNKM_ARGS[@]}"
SNK_EXIT=$?
set -e
echo "[wrapper] snakemake finished with exit=$SNK_EXIT"

# Free airbag before aggregation
echo "[wrapper] freeing airbag before aggregation"
rm -f "$AIRBAG_FILE" 2>/dev/null || true
sync || true

# Prune logs older than this run start
echo "[wrapper] pruning logs older than $(date -r "$START_TS" 2>/dev/null || date -d "@$START_TS")"
if find "$EXP/slurm" -type f -name "*.log" -newermt "@$START_TS" -print >/dev/null 2>&1; then
  # GNU find supports -newermt
  find "$EXP/slurm" -type f -name "*.log" ! -newermt "@$START_TS" -delete 2>/dev/null || true
else
  # BSD find: make a reference file and use -newer
  REF="$EXP/.start_ref"
  # Touch with the start timestamp
  touch -t "$(date -r "$START_TS" +"%Y%m%d%H%M.%S")" "$REF" 2>/dev/null || touch "$REF"
  find "$EXP/slurm" -type f -name "*.log" ! -newer "$REF" -delete 2>/dev/null || true
  rm -f "$REF"
fi

# Run aggregator
echo "[wrapper] running aggregator → $EXP/status/diagnosis_summary.(txt,csv)"
LOG="$EXP/slurm/aggregate_status_postrun.log"
if dd if=/dev/zero of="$EXP/slurm/.log_preflight" bs=64k count=1 oflag=direct status=none 2>/dev/null; then
  rm -f "$EXP/slurm/.log_preflight" 2>/dev/null || true
  set -o pipefail
  python "$repo_root/workflow/scripts/aggregate_status.py" \
    --experiment "$EXP" \
    --status-dir status \
    --repo-root "$repo_root" \
    2>&1 | tee "$LOG"

  AGG_RC=${PIPESTATUS[0]}
  set +o pipefail
  echo "[wrapper] aggregator exited with code $AGG_RC"
else
  echo "[wrapper] WARNING: cannot write to $EXP/slurm; printing aggregator output only."
  python "$repo_root/workflow/scripts/aggregate_status.py" \
    --experiment "$EXP" \
    --status-dir status \
    --repo-root "$repo_root"
fi

exit "$SNK_EXIT"
