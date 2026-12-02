#!/usr/bin/env bash
set -eu

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

OUT_TSV="$1"            
LOG="$2"                
STATUS_FILE="$3"        
shift 3
INPUTS=("$@")           

mkdir -p "$(dirname "$OUT_TSV")" "$(dirname "$LOG")" "$(dirname "$STATUS_FILE")"

write_status() {
  local status="$1"; local severity="$2"; local reason="$3"
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "ALL_SAMPLES" "spacer_counts_merge" "$status" "$severity" "$reason" \
    "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
}

if [ "${#INPUTS[@]}" -eq 0 ]; then
  { echo "[merge] no inputs provided"; } >>"$LOG" 2>&1 || true
  printf "spacer\ttotal_reads\ttotal_umis\n" | gzip -c > "$OUT_TSV"
  write_status "no_input" "soft" "no per-sample TSVs"
  exit 0
fi

{
  echo "[merge] inputs: ${#INPUTS[@]}"
  python "$SCRIPT_DIR/merge_spacer_counts.py" \
    --in "${INPUTS[@]}" \
    --out-global "$OUT_TSV"
} >>"$LOG" 2>&1 || rc=$?

if [ "${rc:-0}" -eq 0 ] && [ -e "$OUT_TSV" ]; then
  if [ -s "$OUT_TSV" ]; then
    write_status "ok" "" ""
  else
    write_status "empty_output" "soft" "merged TSV empty"
  fi
  exit 0
fi

rm -f "$OUT_TSV"
if grep -qiE "permission denied|no space left on device|ioerror|errno" "$LOG"; then
  write_status "io_write_failed" "hard" "filesystem or permissions"
else
  write_status "tool_error" "hard" "merge exited with code ${rc:-0} (see log)"
fi
exit 1
