#!/bin/bash

#SBATCH -J colsums_HVD
#SBATCH -D ./Samples_to_calc/
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./Samples_to_calc/colsums.out
#SBATCH -e ./Samples_to_calc/colsums.err

#Ensure you are in the directory where the input file is located
cd ./Samples_to_calc

module load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_underTissue \
         ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python ./colsums_ExST.py "$@"
