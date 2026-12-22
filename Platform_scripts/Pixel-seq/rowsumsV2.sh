#!/bin/bash
#SBATCH -J pixelseq_rowsums
#SBATCH -D ./Pixel-seq/
#SBATCH --mem=60G
#SBATCH --ntasks-per-node=1
#SBATCH -t 06:00:00
#SBATCH -o ./pixelseq_rowsums.out
#SBATCH -e ./pixelseq_rowsums.err

cd ./Pixel-seq 2>/dev/null || cd ./Pixel-seq 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

python ./Scripts/rowsumsV2.py "$@"
