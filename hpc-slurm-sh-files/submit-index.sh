#!/bin/bash
# Submit fit -> validate -> run for one index (model with no spatially varying
# trend), chained so each step starts only if the previous one succeeded (the
# fit exits with an error if the Hessian is not positive definite, and
# validation exits with an error if any check fails).
#
# Usage:  bash submit-index.sh <index> <start year> <datafile> [skip-fit]
#   e.g.  bash submit-index.sh leaf 1955 SI-x_NH_1950_2026.csv
#         bash submit-index.sh leaf 1955 SI-x_NH_1950_2026.csv skip-fit
#                         # fit file already exists: submit validate -> run only
#
# index: leaf, bloom, frz, damage, gap, frzocc, dmgevt or dmgsev
# start year: first year in the model; no earlier than the first year in the
#   data and at least 10 years before the end year
# datafile: must be in this directory and be named SI-x_NH_1950_<end year>.csv;
#   the model covers <start year>-<end year>
#
# If a step fails, the later steps are cancelled automatically.

set -e
USAGE="Usage: bash submit-index.sh <index> <start year> <datafile> [skip-fit]
  index: leaf, bloom, frz, damage, gap, frzocc, dmgevt or dmgsev; e.g. bash submit-index.sh leaf 1955 SI-x_NH_1950_2026.csv"
INDEX=${1:?$USAGE}
STARTYR=${2:?$USAGE}
DATAFILE=${3:?$USAGE}
MODE=${4:-}

fail() { echo "$1" >&2; exit 1; }

# Check the arguments here, so a typo never queues jobs
case "$INDEX" in
  leaf|bloom|frz|damage|gap|frzocc|dmgevt|dmgsev) ;;
  *) fail "Index must be leaf, bloom, frz, damage, gap, frzocc, dmgevt or dmgsev: $INDEX" ;;
esac
[[ "$STARTYR" =~ ^[0-9]{4}$ ]] || fail "Start year must be a 4-digit year: $STARTYR"
[ -f "$DATAFILE" ] || fail "Data file not found: $DATAFILE"
if [[ $(basename "$DATAFILE") =~ ^SI-x_NH_1950_([0-9]{4})\.csv$ ]]; then
  ENDYR=${BASH_REMATCH[1]}
else
  fail "Data file name must look like SI-x_NH_1950_<end year>.csv: $DATAFILE"
fi
[ $((ENDYR - STARTYR + 1)) -ge 10 ] ||
  fail "Start year $STARTYR leaves fewer than 10 years before the end year ($ENDYR)"

# First year in the data (column named Year, any case, quoted or not)
FIRSTYR=$(awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) { h = tolower($i); gsub(/"/, "", h); if (h == "year") c = i }; next }
                   c && (min == "" || $c + 0 < min) { min = $c + 0 } END { print min }' "$DATAFILE")
[ -n "$FIRSTYR" ] || fail "Could not find a Year column in $DATAFILE"
[ "$STARTYR" -ge "$FIRSTYR" ] ||
  fail "Start year $STARTYR is before the first year in $DATAFILE ($FIRSTYR)"

RUN=$INDEX-$STARTYR-$ENDYR
mkdir -p logs output

if [ "$MODE" = "skip-fit" ]; then
  FIT_FILE=output/si-$INDEX-$STARTYR-$ENDYR-northhemis-noSVC-fit.rds
  [ -f "$FIT_FILE" ] || fail "Not found: $FIT_FILE"
  val=$(sbatch --parsable -J si-validate-$RUN \
          si-2-validate.slurm $INDEX $STARTYR $DATAFILE); val=${val%%;*}
  fit="(skipped)"
elif [ -n "$MODE" ]; then
  fail "Unknown option: $MODE (only skip-fit is allowed)"
else
  # --parsable prints "jobid" or "jobid;cluster"; keep only the job ID
  fit=$(sbatch --parsable -J si-fit-$RUN \
          si-1-fit.slurm $INDEX $STARTYR $DATAFILE); fit=${fit%%;*}
  val=$(sbatch --parsable -J si-validate-$RUN \
          --dependency=afterok:$fit --kill-on-invalid-dep=yes \
          si-2-validate.slurm $INDEX $STARTYR $DATAFILE); val=${val%%;*}
fi
run=$(sbatch --parsable -J si-run-$RUN \
        --dependency=afterok:$val --kill-on-invalid-dep=yes \
        si-3-run.slurm $INDEX $STARTYR $DATAFILE); run=${run%%;*}

echo "Submitted $INDEX, $STARTYR-$ENDYR ($DATAFILE), no SVC: fit $fit -> validate $val -> run $run"
echo "Logs: logs/si-fit-$RUN-$fit.out, logs/si-validate-$RUN-$val.out, logs/si-run-$RUN-$run.out"
