#!/bin/bash
#SBATCH --job-name=density_filter_BarcodeMatrixFeature
#SBATCH --output=./density_filter_BarcodeMatrixFeature.out
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G


module load scanpy/1.9.8-foss-2023a

# ---- Add one line per sample (prefix matches barcodes/rowsums filenames) ---
SAMPLES=(
    "$1"
    # "GSM9460489_Seq-Scope-X-..."
    # "GSM9460490_Seq-Scope-X-..."
)
# ---------------------------------------------------------------------------

STRICTNESS=0.55
OUT_DIR="./output"

for SAMPLE in "${SAMPLES[@]}"; do
    echo "============================================"
    echo "Processing: $SAMPLE"
    echo "============================================"

    BARCODES="./${SAMPLE}-barcodes.tsv"
    ROWSUMS="../Stats_files/${SAMPLE}_rowsums.csv"

    if [ ! -f "$BARCODES" ]; then
        echo "ERROR: barcodes file not found: $BARCODES"
        continue
    fi
    if [ ! -f "$ROWSUMS" ]; then
        echo "ERROR: rowsums file not found: $ROWSUMS"
        continue
    fi

    python density_filter_BarcodeMatrixFeature.py \
        "$BARCODES" \
        "$ROWSUMS" \
        --strictness "$STRICTNESS" \
        --out-dir "$OUT_DIR" \
        --plot

    echo ""
done

echo "All samples done."
