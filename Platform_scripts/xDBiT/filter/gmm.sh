#!/bin/bash
#SBATCH --job-name=gmm_filter
#SBATCH --output=./filter/gmm.out
#SBATCH --error=./filter/gmm.err
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4


###############################################################################
# run_knee_filter.sh
# Loads required modules and runs knee_filter.R (gmm cutoff) on every
# .csv file found two directories up from the Filtering scripts folder.
###############################################################################
set -euo pipefail

## ---- Load modules ------------------------------------------------------
ml load RStudio-Server/2025.09.2+418-foss-2025a-R-4.5.1
module load R/4.5.1-gfbf-2025a
module load R-bundle-Bioconductor/3.22-foss-2025a-R-4.5.1

## ---- Move into the scripts directory ------------------------------------
cd ./xDBiT/filter/

## ---- Set output directory ------------------------------------------------
OUTDIR="./filter/Output_gmm/"
mkdir -p "$OUTDIR"

## ---- Loop over all CSV files two levels up --------------------------------
shopt -s nullglob
csv_files=(./*.csv)

if [ ${#csv_files[@]} -eq 0 ]; then
  echo "No .csv files found in ../../ -- nothing to do." >&2
  exit 1
fi

echo "Found ${#csv_files[@]} CSV file(s) to process."

for f in "${csv_files[@]}"; do
  echo "=== Processing: $f ==="
  Rscript ./filter/gmm_filter.R --input "$f" --outdir "$OUTDIR" 
done

echo "=== All samples done ==="
