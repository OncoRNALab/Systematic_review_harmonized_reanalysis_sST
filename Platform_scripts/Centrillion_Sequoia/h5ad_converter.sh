#!/bin/bash

#SBATCH --job-name=colsums_h5ad_Centrillion_Sequoia
#SBATCH -D ./Centrillion_Sequoia
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --output=./colsums_%j.out
#SBATCH --error=./colsums_%j.err

#Ensure you are in the directory where the input file is located
cd ./Centrillion_Sequoia 2>/dev/null || cd ./Centrillion_Sequoia 2>/dev/null || true

module load scanpy/1.9.8-foss-2023a 2>/dev/null || module load scanpy 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python ./h5ad_converter.py "$@"
