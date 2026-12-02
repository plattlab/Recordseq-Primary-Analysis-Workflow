#!/usr/bin/env bash
set -eu

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

SAMPLE="$1"
ALL_FASTA="$2"          
UMI_FASTA="${3:-}"      
OUT_TSV="$4"            
LOG="$5"                
STATUS_FILE="$6"         

mkdir -p "$(dirname "$OUT_TSV")" "$(dirname "$LOG")" "$(dirname "$STATUS_FILE")"

write_status() {
  local status="$1"; local severity="$2"; local reason="$3"
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "$SAMPLE" "spacer_counts" "$status" "$severity" "$reason" \
    "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
}

if [ ! -s "$ALL_FASTA" ]; then
  { echo "[spacer_counts] all.fasta missing or empty: $ALL_FASTA"; } >>"$LOG" 2>&1 || true
  # Write a header-only table: the rule's output must exist, otherwise this
  # sample fails and, through spacer_counts_merge, blocks every alignment.
  printf 'spacer\tsample\tn_reads\tn_umis\n' | gzip -c >"$OUT_TSV"
  write_status "input_missing" "soft" "all.fasta missing or empty"
  exit 0
fi

{
  echo "[spacer_counts] sample=$SAMPLE"
  echo "[spacer_counts] all_fasta=$ALL_FASTA"
  echo "[spacer_counts] umi_fasta=${UMI_FASTA:-<none>}"
  echo "[spacer_counts] out_tsv=$OUT_TSV"
  python "$SCRIPT_DIR/spacer_count_table.py" \
    --all-fasta "$ALL_FASTA" \
    ${UMI_FASTA:+--umi-fasta "$UMI_FASTA"} \
    --sample "$SAMPLE" \
    --out-tsv "$OUT_TSV"
} >>"$LOG" 2>&1 || rc=$?

if [ "${rc:-0}" -eq 0 ] && [ -e "$OUT_TSV" ]; then
  if [ -s "$OUT_TSV" ]; then
    write_status "ok" "" ""
  else
    write_status "no_counts" "soft" "output TSV empty"
  fi
  exit 0
fi

rm -f "$OUT_TSV"
if grep -qiE "permission denied|no space left on device|ioerror|errno" "$LOG"; then
  write_status "io_write_failed" "hard" "filesystem or permissions"
else
  write_status "tool_error" "hard" "count script exited with code ${rc:-0} (see log)"
fi
exit 1
