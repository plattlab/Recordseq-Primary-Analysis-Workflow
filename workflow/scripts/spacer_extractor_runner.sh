#!/usr/bin/env bash
# spacer_extractor_runner.sh
set -u

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

SAMPLE="$1"
INFASTA="$2"
OUTPATH="$3"
OUTNAME="$4"
OUT_ALL="$5"
OUT_UNIQ="$6"
LOG="$7"
STATUS_FILE="$8"
UMI="$9"
UMI_L="${10}"
LBC="${11}"
DR1="${12}"
DR2="${13}"
DRFULL="${14}"
INFOFILE="${15}"
MULTI_SPACER_REQUIRE_LBC="${16}"
MAX_EXPECTED_SPACERS_PER_READ="${17}"
WASTED="${18:-off}"
MIN_LEN="${19:-20}"
MAX_LEN="${20:-180}"

mkdir -p "$OUTPATH" "$(dirname "$STATUS_FILE")"

# pywfa comes from the rule's environment (pinned in envs/spacerExtractor.yml).
# Only if that environment has none (Euler --use-envmodules runs) fall back to
# a user install in $HOME/resources/software. Prepending that folder
# unconditionally let whatever pywfa was in it shadow the pinned one.
if ! python -c "import pywfa" >/dev/null 2>&1; then
  export PYTHONPATH="$HOME/resources/software:${PYTHONPATH:-}"
fi
PYWFA_PINNED="0.5.1"
python - "$PYWFA_PINNED" >"$LOG" 2>&1 <<'PY'
import sys, importlib.metadata as md
try:
    import pywfa
    v = md.version("pywfa")
    print(f"[spacer_extractor] pywfa {v} from {pywfa.__file__}")
    if v != sys.argv[1]:
        print(f"[spacer_extractor] WARNING: pywfa {v} is not the pinned {sys.argv[1]}; results can differ")
except Exception as e:
    print(f"[spacer_extractor] pywfa not importable: {e!r}")
PY
python "$SCRIPT_DIR/spacerExtractor.py" \
  --inFile "$INFASTA" --outPath "$OUTPATH" --outName "$OUTNAME" \
  --UMI "$UMI" --UMIlength "$UMI_L" --minLength "$MIN_LEN" --maxLength "$MAX_LEN" --wastedReads "$WASTED" \
  --drOne "$DR1" --drTwo "$DR2" --drFull "$DRFULL" --LBC "$LBC" \
  --infoFile "$INFOFILE" \
  --multiSpacerRequireLBC "$MULTI_SPACER_REQUIRE_LBC" --maxExpectedSpacersPerRead "$MAX_EXPECTED_SPACERS_PER_READ" >>"$LOG" 2>&1
rc=$?

write_status() {
  local status="$1"; local severity="$2"; local reason="$3"
  printf 'sample\t%s\nrule\t%s\nstatus\t%s\nseverity\t%s\nreason\t%s\ntimestamp\t%s\njob_slurm_id\t%s\n' \
    "$SAMPLE" "spacer_extractor" "$status" "$severity" "$reason" \
    "$(date -u +%FT%TZ)" "${SLURM_JOB_ID:-}" >"$STATUS_FILE"
}

# --- Success criteria: the extractor exited 0 and wrote its outputs.
# The outputs alone prove nothing: they are opened when the run starts, so a
# run killed halfway (e.g. out of memory) leaves them on disk, half written.
if [ "$rc" -eq 0 ]; then
  if [ -e "$OUT_ALL" ] && [ -e "$OUT_UNIQ" ]; then
    if [ -s "$OUT_UNIQ" ]; then
      write_status "ok" "" ""
    else
      write_status "no_spacer" "soft" "unique.fasta empty"
    fi
    exit 0
  fi
  write_status "tool_error" "hard" "extractor exited 0 but did not write its outputs"
  exit 1
fi

# --- The extractor failed. Expected outcomes that only mean "no spacers here"
# give empty outputs so the rest of the pipeline can go on.
write_empty_outputs() {
  : >"$OUT_ALL"; : >"$OUT_UNIQ"
  if [ "$UMI" = "on" ]; then : >"$OUTPATH/$OUTNAME.umi.fasta"; fi
}

if grep -q "No LBC found" "$LOG"; then
  write_empty_outputs
  write_status "no_lbc" "soft" "auto LBC not found"
  exit 0
fi

if ! grep -qm1 '^>' "$INFASTA"; then
  write_empty_outputs
  write_status "empty_fasta" "soft" "no FASTA records"
  exit 0
fi

if grep -qiE "permission denied|no space left on device|ioerror|errno" "$LOG"; then
  write_status "io_write_failed" "hard" "filesystem or permissions"
else
  write_status "tool_error" "hard" "extractor exited with code $rc (see log)"
fi
exit 1
