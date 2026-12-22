#!/bin/bash
#SBATCH -J rowsums_seqscope
#SBATCH -D ./seq-scope_miseq
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 2:00:00
#SBATCH -o ./rowsums_seqscope_%j.out
#SBATCH -e ./rowsums_seqscope_%j.err

cd ./Seq-scope_MiSeq 2>/dev/null || cd ./Seq-scope_MiSeq 2>/dev/null || true

module load SciPy-bundle/2026.05-gfbf-2026.1 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

python ./Scripts/barcode_feature_matrix_to_rowsums.py "${@:-.}"
