#!/bin/bash
#SBATCH --job-name=umi_density
#SBATCH --mem=16G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# -----------------------------------------------------------------------------
# Step 3 of the UMI40 pipeline: depth-matched UMI density (UMI40) per sample.
#
# For each sample in the manifest, preseqR fits a species accumulation curve to
# the clone-size histogram of the random 5 % pilot (step 2). The observed UMI
# count of the full dataset (U_full, from the count table) is then rescaled to
# the reference depth n_ref:
#
#     U(n_ref) = U_full * f(n_ref) / f(R_full)
#     UMI40    = U(n_ref) / tissue-covered area
#
# where f is the fitted curve, R_full the number of raw read pairs of the full
# dataset and n_ref = 40 reads/um2 x tissue-covered area. A 95 % confidence
# interval is obtained by resampling the clones of the pilot histogram
# (B = 200 bootstrap replicates, seed 42).
#
# Manifest (tab-separated, with header):
#   samplename  hist  U_full  R_full  n_ref  area_um2
#     hist      path to the clone-size histogram (clone size <TAB> number of clones)
#     U_full    UMIs in the tissue-covered features of the full count table
#     R_full    raw read pairs of the full dataset
#     n_ref     reference depth in read pairs (40 x area_um2)
#     area_um2  tissue-covered feature area in um2
#
# Output  <outdir>/umi_density_all_results.tsv   one row per sample
#         <outdir>/umi_density_all.log           preseqR messages per sample
# Failed samples are logged and skipped; they do not stop the batch.
#
# Usage   mkdir -p logs
#         sbatch 03_umi_density.sh <manifest.tsv> <outdir>
#
# Software: R 4.6.1, preseqR 4.0.0 (Deng et al., 2015)
# -----------------------------------------------------------------------------

set -uo pipefail   # not -e: one failing sample must not stop the batch

usage="usage: sbatch $0 <manifest.tsv> <outdir>"
manifest="${1:?$usage}"
outdir="${2:?$usage}"

mkdir -p logs "$outdir"
OUT="${outdir}/umi_density_all_results.tsv"
LOG="${outdir}/umi_density_all.log"
: > "$LOG"
rm -f "$OUT"

module purge
module load R-bundle-CRAN/2026.07-foss-2026.1
export OPENBLAS_NUM_THREADS=1

n_ok=0; n_fail=0
while IFS=$'\t' read -r samplename hist U_full R_full n_ref area; do
    [[ -z "$samplename" || "$samplename" == \#* ]] && continue
    echo "=== ${samplename} ===" | tee -a "$LOG"

    export HIST_FILE="$hist" \
           U_FULL="$U_full" R_FULL="$R_full" N_REF="$n_ref" \
           AREA="$area" B=200 SEED=42 SAMPLENAME="$samplename" OUT="$OUT"

    if Rscript - <<'REOF' >> "$LOG" 2>&1; then
options(bitmapType = "cairo")
library(preseqR)

hist_file <- Sys.getenv("HIST_FILE")
U_full    <- as.numeric(Sys.getenv("U_FULL"))
R_full    <- as.numeric(Sys.getenv("R_FULL"))
n_ref     <- as.numeric(Sys.getenv("N_REF"))
area      <- as.numeric(Sys.getenv("AREA"))
B         <- as.integer(Sys.getenv("B"))
seed      <- as.integer(Sys.getenv("SEED"))
samplename <- Sys.getenv("SAMPLENAME")

if (!file.exists(hist_file) || file.info(hist_file)$size == 0)
    stop("histogram not found or empty: ", hist_file)

h <- read.table(hist_file); colnames(h) <- c("k", "n")
h <- h[order(h$k), ]
h <- merge(data.frame(k = 1:max(h$k)), h, all.x = TRUE); h$n[is.na(h$n)] <- 0

P        <- sum(h$k * h$n)
distinct <- sum(h$n)
dup_pct  <- 100 * (1 - distinct / P)
cat(sprintf("pilot depth %d pairs | distinct %d | dup %.2f%%\n", P, distinct, dup_pct))

est  <- preseqR.rSAC.bootstrap(as.matrix(h), r = 1, times = 30, conf = 0.95)
f_at <- function(n) tryCatch(est$f(n / P), error = function(e) NA)
fR   <- f_at(R_full)
if (is.na(fR)) stop("preseqR could not evaluate the curve at full depth")
U_ref <- U_full * f_at(n_ref) / fR

sizes <- rep(h$k, h$n); D <- length(sizes); kmax <- max(sizes)
set.seed(seed)
reps <- numeric(B); ok <- 0; fails <- 0
for (b in 1:B) {
    s  <- sample(sizes, D, replace = TRUE)
    tb <- tabulate(s, nb = kmax)
    hs <- data.frame(k = which(tb > 0), n = tb[tb > 0])
    Ps <- sum(hs$k * hs$n)
    gb <- tryCatch(suppressWarnings(preseqR.rSAC(as.matrix(hs))), error = function(e) NULL)
    if (is.null(gb)) { fails <- fails + 1; next }
    fRb <- tryCatch(gb(R_full / Ps), error = function(e) NA)
    fnb <- tryCatch(gb(n_ref / Ps), error = function(e) NA)
    if (is.na(fRb) || is.na(fnb) || fRb <= 0) { fails <- fails + 1; next }
    ok <- ok + 1; reps[ok] <- U_full * fnb / fRb
}
reps <- reps[1:ok]
if (ok < 20) stop(sprintf("only %d/%d replicates succeeded", ok, B))

ci      <- quantile(reps, c(0.025, 0.975))
dens    <- U_ref / area
dens_ci <- ci / area
cat(sprintf("U(n_ref) = %.0f  [95%% CI: %.0f - %.0f]  (%d/%d replicates)\n",
            U_ref, ci[1], ci[2], ok, B))
cat(sprintf("UMIs/um2 = %.4f  [95%% CI: %.4f - %.4f]\n", dens, dens_ci[1], dens_ci[2]))

out_row <- data.frame(
    samplename      = samplename,
    pilot_pairs     = P,
    pilot_distinct  = distinct,
    pilot_dup_pct   = round(dup_pct, 2),
    U_full          = U_full,
    R_full          = R_full,
    n_ref           = n_ref,
    U_n_ref         = round(U_ref),
    U_n_ref_ci_lo   = round(ci[1]),
    U_n_ref_ci_hi   = round(ci[2]),
    UMIs_per_um2    = signif(dens, 5),
    UMIs_per_um2_lo = signif(dens_ci[1], 5),
    UMIs_per_um2_hi = signif(dens_ci[2], 5),
    bootstrap_ok    = ok,
    bootstrap_fails = fails
)
write.table(out_row, Sys.getenv("OUT"), sep = "\t", row.names = FALSE,
            col.names = !file.exists(Sys.getenv("OUT")),
            append = file.exists(Sys.getenv("OUT")), quote = FALSE)
REOF
        n_ok=$((n_ok+1))
        echo "    OK" | tee -a "$LOG"
    else
        n_fail=$((n_fail+1))
        echo "    FAILED (see umi_density_all.log)" | tee -a "$LOG"
    fi
done < <(tail -n +2 "$manifest")

echo "----------------------------------------"
echo "Done: ${n_ok} succeeded, ${n_fail} failed."
echo "Combined table: ${OUT}"
[[ -s "$OUT" ]] && column -t "$OUT" || echo "WARNING: no results written - check $LOG"
