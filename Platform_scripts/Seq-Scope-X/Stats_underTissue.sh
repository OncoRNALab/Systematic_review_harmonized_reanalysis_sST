#!/bin/bash
#SBATCH -J stats_Seq-Scope-X
#SBATCH -D ./Seq-Scope-X/
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./Stats_underTissue_%j.out
#SBATCH -e ./Stats_underTissue_%j.err

cd ./Seq-Scope-X 2>/dev/null || cd ./Seq-Scope-X 2>/dev/null || true

module load SciPy-bundle/2026.05-gfbf-2026.1 2>/dev/null || module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || module load scanpy 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

python ./Stats_underTissue.py "${@:-.}"
