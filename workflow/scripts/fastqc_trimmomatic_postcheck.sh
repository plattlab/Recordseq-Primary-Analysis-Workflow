#!/usr/bin/env bash
set -u

SAMPLE="$1"
RAW="$2"
OUT="$3"
LOG="$4"
FASTQC_DIR="$5"
STATUS_FILE="$6"
THREADS="$7"
MIN_RAW_READS="$8"

mkdir -p "$(dirname "$OUT")" "$FASTQC_DIR" "$(dirname "$STATUS_FILE")"

rule_name="run_fastqc_trimmomatic"

GZ=0; gzip -t "$RAW" >>"$LOG" 2>&1 || GZ=1
if [ "$GZ" -ne 0 ]; then
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nthresholds_min_raw_reads\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "$SAMPLE" "$rule_name" "corrupt_raw" "hard" "$MIN_RAW_READS" "gzip test failed" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
  exit 1
fi

NEED=$(( MIN_RAW_READS * 4 ))
RAW_LINES=$(zcat -f "$RAW" 2>>"$LOG" | head -n "$NEED" | wc -l)
RAW_READS=$(( RAW_LINES / 4 ))

BELOW=0
PRE_STATUS=""
PRE_REASON=""
if [ "$RAW_READS" -eq 0 ]; then
  BELOW=1
  PRE_STATUS="empty_raw"
  PRE_REASON="below min_raw_reads"
elif [ "$RAW_READS" -lt "$MIN_RAW_READS" ]; then
  BELOW=1
  PRE_STATUS="below_threshold"
  PRE_REASON="below min_raw_reads"
fi

fastqc -t "$THREADS" "$RAW" --outdir "$FASTQC_DIR" >>"$LOG" 2>&1 || true
# -phred33: Illumina has written Phred+33 since 2011. Trimmomatic's automatic
# detection needs some low-quality bases and stops with "Unable to detect
# quality encoding" on libraries without them.
rc=0
trimmomatic SE -threads "$THREADS" -phred33 "$RAW" "$OUT" \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:75 >>"$LOG" 2>&1 || rc=$?

# Trimmomatic creates the output before it reads anything, so only its exit
# code says whether the trimmed FASTQ is complete.
if [ "$rc" -eq 0 ] && [ -e "$OUT" ]; then
  if [ "$BELOW" -eq 1 ]; then
    printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nthresholds_min_raw_reads\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
      "$SAMPLE" "$rule_name" "$PRE_STATUS" "soft" "$MIN_RAW_READS" "$PRE_REASON" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
    exit 0
  else
    printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nthresholds_min_raw_reads\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
      "$SAMPLE" "$rule_name" "ok" "info" "$MIN_RAW_READS" "" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
    exit 0
  fi
fi

rm -f "$OUT"
if [ "$BELOW" -eq 1 ]; then
  : | gzip -c >"$OUT"
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nthresholds_min_raw_reads\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "$SAMPLE" "$rule_name" "$PRE_STATUS" "soft" "$MIN_RAW_READS" "$PRE_REASON" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
  exit 0
fi

printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nthresholds_min_raw_reads\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
  "$SAMPLE" "$rule_name" "trim_failed" "hard" "$MIN_RAW_READS" "trimmomatic exited with code $rc" "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
exit 1
