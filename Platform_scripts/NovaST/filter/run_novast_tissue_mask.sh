#!/bin/bash
#SBATCH --job-name=novast_tissue_mask
#SBATCH --output=novast_tissue_mask_%j.out
#SBATCH --error=novast_tissue_mask_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=300G

set -euo pipefail

python novast_tissue_mask.py \
    GSM8093732_Replicate_4_BC_Coords.pickle \
    ../GSM8093732_Replicate_4.gem.txt \
    GSM8093732 \
    --open-um 15 --close-um 30

echo "Job finished: $(date)"
