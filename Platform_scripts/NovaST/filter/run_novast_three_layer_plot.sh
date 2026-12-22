#!/bin/bash
#SBATCH --job-name=novast_three_layer
#SBATCH --output=novast_three_layer_%j.out
#SBATCH --error=novast_three_layer_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=300G

set -euo pipefail

python novast_three_layer_plot.py \
    GSM8093732_Replicate_4_BC_Coords.pickle \
    ../GSM8093732_Replicate_4.gem.txt \
    GSM8093732_true_tissue_spots.csv \
    GSM8093732

echo "Job finished: $(date)"
