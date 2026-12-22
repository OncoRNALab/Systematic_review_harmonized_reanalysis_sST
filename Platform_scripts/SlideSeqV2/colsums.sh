#!/bin/bash

#SBATCH -J colsums_HVD
#SBATCH -D ./SlideSeqV2/
#SBATCH --mem=30G
#SBATCH --ntasks-per-node=1
#SBATCH -t 1:59:00
#SBATCH -o ./colsums_%j.out
#SBATCH -e ./colsums_%j.err

#Ensure you are in the directory where the input file is located
cd ./SlideSeqV2 2>/dev/null || cd ./SlideSeqV2 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python ./Scripts/colsums.py "$@"
