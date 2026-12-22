#!/bin/bash
#SBATCH -J count_table_VisiumHD
#SBATCH -D ./VisiumHD
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./count_table_VisiumHD.out
#SBATCH -e ./count_table_VisiumHD.err

# Set working directory
cd ./VisiumHD

# Load modules (Arrow for parquet support and scanpy)
module load Arrow/14.0.1-gfbf-2023a
module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

# Run python script
if [ $# -eq 0 ]; then
    python ./VisiumHD/Input
else
    python ./Stats_VisiumHD.py "$@"
fi
