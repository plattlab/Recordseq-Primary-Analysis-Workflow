#!/usr/bin/env bash
set -u -o pipefail

SAMPLE="$1"
INFASTQ="$2"
OUTFASTA="$3"
LOG="$4"
STATUS_FILE="$5"

mkdir -p "$(dirname "$OUTFASTA")" "$(dirname "$STATUS_FILE")"

rc=0
zcat -f "$INFASTQ" 2>>"$LOG" | seqtk seq -A - >"$OUTFASTA" 2>>"$LOG" || rc=$?

# Success needs both commands to exit 0 (pipefail); the redirect creates the
# output even when zcat or seqtk fails, so its existence proves nothing.
if [ "$rc" -eq 0 ]; then
  if [ -s "$OUTFASTA" ]; then
    printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
      "$SAMPLE" "fastq_to_fasta" "ok" "" "" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
  else
    printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
      "$SAMPLE" "fastq_to_fasta" "empty_trimmed" "soft" "trimmed fastq empty" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
  fi
  exit 0
fi
rm -f "$OUTFASTA"

GZ=0; gzip -t "$INFASTQ" >>"$LOG" 2>&1 || GZ=1
if [ "$GZ" -ne 0 ]; then
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "$SAMPLE" "fastq_to_fasta" "corrupt_trimmed_fastq" "hard" "gzip test failed - file possibly corrupted" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
  exit 1
fi

printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
  "$SAMPLE" "fastq_to_fasta" "fastx_failed" "hard" "zcat | seqtk exited with code $rc" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
exit 1
