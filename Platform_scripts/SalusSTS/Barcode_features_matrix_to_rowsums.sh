#!/bin/bash
#SBATCH -J rowsums_salus
#SBATCH -D ./Salus/
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 4:00:00
#SBATCH --mail-user=hanne.vandroogenbroeck@ugent.be
#SBATCH --mail-type=FAIL
#SBATCH -o ./rowsums_salus_%j.out
#SBATCH -e ./rowsums_salus_%j.err

cd .Salus 2>/dev/null || cd ./Salus 2>/dev/null || true

module load SciPy-bundle/2026.05-gfbf-2026.1 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_files_HVD ./Stats_underTissue ./gene_summary_underTissue

# Default to mouse_testis if no sample directory argument is provided
if [ $# -eq 0 ]; then
    set -- "mouse_testis"
fi

python ./Barcode_features_matrix_to_rowsums.py "$@"
