#!/bin/bash
#SBATCH -J count_table_MAGICseq
#SBATCH -D ./MAGIC-seq
#SBATCH --mem=16G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o ./count_table_MAGICseq.out
#SBATCH -e ./count_table_MAGICseq.err

cd ./non-filtered-count-tables
module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_underTissue \
         ./gene_summary_underTissue

CURRENT_DEPTH=${1:-""}
TARGET_DEPTH=${2:-""}

SAMPLES=(
    "Mouse_Adult_Organ_T9_70_50um/Cerebellum/raw"
    "Mouse_Adult_Organ_T9_70_50um/Olfactory_bulb/raw"
    "Mouse_Embryo_M9_150_20um/E17-1/raw"
    "Mouse_Embryo_M9_150_20um/P0-1/raw"
    "Mouse_Embryo_M9_150_20um/P4-1/raw"
)

for prefix in "${SAMPLES[@]}"; do
    echo "Processing sample: $prefix"

    if [[ -n "$CURRENT_DEPTH" && -n "$TARGET_DEPTH" ]]; then
        python ./BSL_MAGICseq.py "$prefix" "$CURRENT_DEPTH" "$TARGET_DEPTH"
    else
        python ./BSL_MAGICseq.py "$prefix"
    fi

    echo "  Done: $prefix"
done

echo "All samples processed."
