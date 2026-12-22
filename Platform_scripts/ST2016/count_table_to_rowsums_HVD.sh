#!/bin/bash
#SBATCH -J count_table_ST2016
#SBATCH -D ./ST2016
#SBATCH --mem=16G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH --mail-user=jasper.anckaert@ugent.be
#SBATCH --mail-type=FAIL
#SBATCH -o ./count_table_ST2016_%j.out
#SBATCH -e ./count_table_ST2016_%j.err

cd ./ST2016 2>/dev/null || cd ./ST2016 2>/dev/null || true

module load scanpy/1.9.8-foss-2023a 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

# If arguments are passed, process those; otherwise loop over all matching count matrices
if [ $# -gt 0 ]; then
    for tsv_file in "$@"; do
        [ -e "$tsv_file" ] || continue
        sample=$(basename "$tsv_file" | sed 's/_count_matrix-1\.tsv//; s/\.tsv//')
        echo "Processing sample: $sample ($tsv_file)"
        python ./Scripts/count_table_to_rowsums_HVD.py "$tsv_file" "$sample"
        echo "  Done: $sample"
    done
else
    for tsv_file in *_count_matrix-1.tsv; do
        [ -e "$tsv_file" ] || continue
        sample="${tsv_file/_count_matrix-1.tsv/}"
        echo "Processing sample: $sample ($tsv_file)"
        python ./Scripts/count_table_to_rowsums_HVD.py "$tsv_file" "$sample"
        echo "  Done: $sample"
    done
fi

echo "All samples processed."
