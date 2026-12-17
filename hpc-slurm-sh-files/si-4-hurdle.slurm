#!/bin/bash
### Step 4: hurdle combination (occurrence x conditional model)
### Usage: sbatch si-4-hurdle.slurm <hurdle> <start year> <datafile>
###   hurdle: dmgexp (dmgevt x dmgsev) or frzexp (frzocc x frz)
###   start year: e.g. 1955; datafile: SI-x_NH_1950_<end year>.csv
### Run only after si-2-validate has passed for BOTH of the hurdle's models
### (the script checks the validation reports and stops otherwise), e.g.
###   sbatch --dependency=afterok:<frzocc validate job>:<frz validate job> \
###     si-4-hurdle.slurm frzexp 1955 SI-x_NH_1950_2026.csv

#SBATCH --job-name=si-hurdle
#SBATCH --account=klprudic
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
## Single-threaded; CPUs are requested only for memory (5 GB each on Puma).
## Holds the joint-precision factors of two models at once, so more memory
## than si-3-run: 10 CPUs = 50 GB. Adjust after the first run (peak memory
## is logged).
#SBATCH --cpus-per-task=10
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ezylstra@arizona.edu

USAGE="Usage: sbatch si-4-hurdle.slurm <hurdle> <start year> <datafile>"
HURDLE=${1:?$USAGE}
STARTYR=${2:?$USAGE}
DATAFILE=${3:?$USAGE}

module load gnu13
module load gdal/3.8.5
module load R/4.5.2

export LD_PRELOAD=/opt/ohpc/pub/libs/gnu13/openblas/0.3.21/lib/libopenblas.so
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

Rscript si-4-hurdle.R "$HURDLE" "$STARTYR" "$DATAFILE"
