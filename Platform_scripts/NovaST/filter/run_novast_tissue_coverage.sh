#!/bin/bash
#SBATCH --job-name=novast_tissue_coverage
#SBATCH --output=novast_tissue_coverage_%j.out
#SBATCH --error=novast_tissue_coverage_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=150G
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1

set -euo pipefail

# Add the SciPy-bundle/pandas module you used successfully before, e.g.:
# module load SciPy-bundle/2023.11-gfbf-2023b

cd "${SLURM_SUBMIT_DIR}"

PICKLE_FILE="GSM8372200_Replicate_7_BC_Coords.pickle"
GEM_FILE="../GSM8372200_Replicate_7.gem.txt"
OUTDIR="novast_tissue_results_GSM8372200"
CHUNKSIZE=5000000

mkdir -p "${OUTDIR}"

echo "Job started: $(date)"
echo "Host: $(hostname)"

if [ ! -f "${PICKLE_FILE}" ]; then
    echo "ERROR: ${PICKLE_FILE} not found in $(pwd)"
    exit 1
fi
if [ ! -f "${GEM_FILE}" ]; then
    echo "ERROR: ${GEM_FILE} not found in $(pwd)"
    exit 1
fi

echo "Running novast_tissue_coverage.py..."
python novast_tissue_coverage.py \
    "${PICKLE_FILE}" \
    "${GEM_FILE}" \
    "${OUTDIR}/novast" \
    --chunksize "${CHUNKSIZE}" \
    --img-size 6000

echo "Job finished: $(date)"
