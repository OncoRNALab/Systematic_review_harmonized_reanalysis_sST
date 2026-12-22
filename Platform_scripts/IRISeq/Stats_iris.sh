#!/bin/bash
#SBATCH -J count_table_IRIS
#SBATCH -D ./IRISeq
#SBATCH --mem=32G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./count_table_IRIS.out
#SBATCH -e ./count_table_IRIS.err

cd ./IRISeq 2>/dev/null || cd ./IRISeq 2>/dev/null

module load scanpy/1.10.4-foss-2024a

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

python -u ./Scripts/Stats_iris.py "${1:-.}"
