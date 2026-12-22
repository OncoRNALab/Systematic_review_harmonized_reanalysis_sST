#!/bin/bash

#SBATCH -J colsums_DBiT
#SBATCH -D ./DBiT/
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./colsums.out
#SBATCH -e ./colsums.err

#Ensure you are in the directory where the input file is located
cd ./DBiT

module load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_files ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python ./colsums_DBiT.py "$1"
