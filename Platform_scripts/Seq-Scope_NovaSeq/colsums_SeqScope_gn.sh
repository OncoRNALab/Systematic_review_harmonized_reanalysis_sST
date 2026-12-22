#!/bin/bash

#SBATCH -J colsums_SeqScope_gn
#SBATCH -D ./Seq-scope/12773392/deep_pixel
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./Seq-scope/12773392/deep_pixel/Scripts/colsums.out
#SBATCH -e./Seq-scope/12773392/deep_pixel/Scripts/colsums.err

#Ensure you are in the directory where the input file is located
cd ./Seq-scope/12773392/deep_pixel 2>/dev/null || cd ./Seq-scope/12773392/deep_pixel 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python./Seq-scope/12773392/deep_pixel/Scripts/colsums_SeqScope_gn.py "$@"
