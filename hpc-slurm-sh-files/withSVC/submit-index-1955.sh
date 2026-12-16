#!/bin/bash
# Submit fit -> validate -> run for one index, chained so each step starts
# only if the previous one succeeded (validation exits with an error if any
# check fails, so the run step will not start).
#
# Usage:  bash submit-index-1955.sh <index> <datafile>
#   e.g.  bash submit-index-1955.sh leaf SI-x_NH_1950_2026.csv
#
# The data file must be in this directory and be named
# SI-x_NH_1950_<end year>.csv; the models cover 1955-<end year>.
#
# If a step fails, the later steps are cancelled automatically.

set -e
USAGE="Usage: bash submit-index-1955.sh <index> <datafile>   (index: leaf, bloom, frz or damage; datafile: SI-x_NH_1950_<end year>.csv)"
INDEX=${1:?$USAGE}
DATAFILE=${2:?$USAGE}

if [ ! -f "$DATAFILE" ]; then
  echo "Data file not found: $DATAFILE" >&2; exit 1
fi
if [[ $(basename "$DATAFILE") =~ ^SI-x_NH_1950_([0-9]{4})\.csv$ ]]; then
  ENDYR=${BASH_REMATCH[1]}
else
  echo "Data file name must look like SI-x_NH_1950_<end year>.csv: $DATAFILE" >&2; exit 1
fi

RUN=1955-$ENDYR-$INDEX
mkdir -p logs output

# --parsable prints "jobid" or "jobid;cluster"; keep only the job ID
fit=$(sbatch --parsable -J si-fit-$RUN si-1-fit-1955.slurm $INDEX $DATAFILE); fit=${fit%%;*}
val=$(sbatch --parsable -J si-validate-$RUN \
        --dependency=afterok:$fit --kill-on-invalid-dep=yes \
        si-2-validate-1955.slurm $INDEX $DATAFILE); val=${val%%;*}
run=$(sbatch --parsable -J si-run-$RUN \
        --dependency=afterok:$val --kill-on-invalid-dep=yes \
        si-3-run-1955.slurm $INDEX $DATAFILE); run=${run%%;*}

echo "Submitted $INDEX, 1955-$ENDYR ($DATAFILE): fit $fit -> validate $val -> run $run"
echo "Logs: logs/si-fit-$RUN-$fit.out, logs/si-validate-$RUN-$val.out, logs/si-run-$RUN-$run.out"
