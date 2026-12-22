#!/bin/bash

#SBATCH -J colsums_MC-ST
#SBATCH -D ./MC-ST/
#SBATCH --mem=30G
#SBATCH --ntasks-per-node=1
#SBATCH -t 1:59:00
#SBATCH -o ./colsums_%J.out
#SBATCH -e ./colsums_%J.err

#Ensure you are in the directory where the input file is located
cd ./MC-ST

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

module load SciPy-bundle/2025.07-gfbf-2025b

#Execute the script using a relative path or absolute path
python ./colsums.py "$@"
