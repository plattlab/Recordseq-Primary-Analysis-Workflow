#!/usr/bin/env bash
set -euo pipefail

SAMPLE="$1"
SPACER_FASTA="$2"   
EXPERIMENT="$3"
GENOME="$4"
GENOMEPATH="$5"
PLASMIDS="$6"
THREADS="$7"
UMI="$8"
DEBUG="$9"
STATUS_TSV="${10}"
LOG="${11}"
SCRIPTPATH="${12}"
SCRIPTPATH="${SCRIPTPATH//\'/}"   # strip any stray single-quotes passed by the caller
SKIP_DEDUP="${13}"  

BAM="${EXPERIMENT}/outputs/alignments/genomeBams/${SAMPLE}.bam"

mkdir -p "$(dirname "$STATUS_TSV")" \
         "${EXPERIMENT}/outputs/alignments/mergedSams" \
         "${EXPERIMENT}/outputs/alignments/mergedBams" \
         "${EXPERIMENT}/outputs/alignments/genomeBams"

wstatus(){ echo -e "bowtie_alignment\t${SAMPLE}\t$1\t$2\t$3" > "$STATUS_TSV"; }

if [[ -f "$BAM" ]]; then
  wstatus "ok" "" ""
  exit 0
fi

set +e
python "${SCRIPTPATH}/bowtie_alignment.py" \
  --sample "${SAMPLE}" \
  --threads "${THREADS}" \
  --genome "${GENOME}" \
  --genomePath "${GENOMEPATH}" \
  --plasmidList "${PLASMIDS}" \
  --experiment "${EXPERIMENT}" \
  --scriptPath "${SCRIPTPATH}" \
  --umi "${UMI}" \
  --debug "${DEBUG}" \
  --spacerFasta "${SPACER_FASTA}" \
  --skip-dedup "${SKIP_DEDUP}" >>"$LOG" 2>&1
rc=$?
set -e

if [[ -f "$BAM" ]]; then
  wstatus "ok" "" ""
  exit 0
fi

REF_FA="${GENOMEPATH}/${GENOME}/${GENOME}.fasta"
intermediate_reason=""

ALL_SAM="${EXPERIMENT}/outputs/alignments/mergedSams/${SAMPLE}.all.sam"
MAP_SAM="${EXPERIMENT}/outputs/alignments/mergedSams/${SAMPLE}.sam"
MERGED_BAM="${EXPERIMENT}/outputs/alignments/mergedBams/${SAMPLE}.merged.bam"
SORTED_BAM="${EXPERIMENT}/outputs/alignments/mergedBams/${SAMPLE}.bam"

if [[ ! -s "$ALL_SAM" ]]; then
  intermediate_reason="missing_or_empty: $(realpath -m "$ALL_SAM")"
elif [[ ! -s "$MAP_SAM" ]]; then
  intermediate_reason="missing_or_empty: $(realpath -m "$MAP_SAM")"
elif [[ ! -s "$MERGED_BAM" ]]; then
  intermediate_reason="missing_or_empty: $(realpath -m "$MERGED_BAM")"
elif [[ ! -s "$SORTED_BAM" ]]; then
  intermediate_reason="missing_or_empty: $(realpath -m "$SORTED_BAM")"
else
  intermediate_reason="final_bam_not_created_from_sorted_stage"
fi

has_headers=0
if [[ -f "$SPACER_FASTA" ]]; then
  if grep -m1 -q '^>' "$SPACER_FASTA"; then has_headers=1; fi
fi

if [[ $has_headers -eq 0 ]]; then
  if [[ ! -f "$REF_FA" ]]; then
    wstatus "empty_input_but_missing_reference" "hard" "Reference FASTA not found: ${REF_FA}"
    exit 1
  fi
  samtools view -b -T "$REF_FA" -o "$BAM" /dev/null
  samtools index "$BAM"
  wstatus "empty_input" "soft" "Spacer FASTA empty; ${intermediate_reason}"
  exit 0
fi

wstatus "align_or_post_fail" "hard" "rc=${rc}; ${intermediate_reason}"
exit 1
