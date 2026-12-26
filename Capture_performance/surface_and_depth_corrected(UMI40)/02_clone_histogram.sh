#!/bin/bash
#SBATCH --job-name=clonehist
#SBATCH --mem=180G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=36:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# -----------------------------------------------------------------------------
# Step 2 of the UMI40 pipeline: build the clone-size histogram.
#
# Clumpify groups identical and near-identical reads (up to 2 substitutions,
# k-mer 31) and marks each kept read with copies=N. In paired-end mode
# clumping is based on read 1, with read 2 kept in sync. From these copy
# numbers a histogram is built: clone size <tab> number of clones. This
# histogram is the input for preseqR (step 3).
#
# The copy numbers are only correct when clumpify sees every read exactly
# once, so all reads are processed in a single pass (no splitting into chunks,
# no prior deduplication).
#
# Input   the trimmed reads from step 1:
#         <sampledir>/<samplename>_1.fastq and _2.fastq   (PE)
#         <sampledir>/<samplename>.fastq                  (SE)
#         where, after step 1, <sampledir> = clumpout_<sample>
#         and <samplename> = <sample>_temptrim
# Output  <sampledir>/clonehist_<samplename>/
#           <samplename>_histpass_1.fastq.gz (+ _2)   deduplicated reads with copies=N
#           <samplename>_names.txt                     read names with copies=N
#           <samplename>_clonehist.txt                 clone size <tab> number of clones
#
# Usage   mkdir -p logs
#         sbatch 02_clone_histogram.sh [--dry-run] <samplename> <sampledir> <SE|PE>
# Example sbatch 02_clone_histogram.sh SRR28047882_random5P_temptrim clumpout_SRR28047882_random5P PE
#
# Temporary files go to $CLUMPIFY_TMPDIR (default: $TMPDIR, else /tmp); point it
# to a disk with enough free space for large inputs.
#
# Software: BBMap/Clumpify 39.19 (Bushnell)
# -----------------------------------------------------------------------------

module purge
module load BBMap/39.19-GCC-13.3.0

set -euo pipefail

usage="usage: sbatch $0 [--dry-run] <samplename> <sampledir> <SE|PE>"

dry_run=false
if [[ "${1:-}" == "--dry-run" ]]; then
	dry_run=true
	shift
fi

samplename="${1:?$usage}"
sampledir="${2:?$usage}"
layout="${3:?$usage}"
threads="${SLURM_CPUS_PER_TASK:-4}"
tmpdir="${CLUMPIFY_TMPDIR:-${TMPDIR:-/tmp}}"

case "$layout" in
	SE|PE) ;;
	*) echo "Error: read layout must be SE or PE, got '${layout}'" >&2; exit 1 ;;
esac

OUT="${sampledir}/clonehist_${samplename}"

if [[ "$layout" == "PE" ]]; then
	inputs=("${sampledir}/${samplename}_1.fastq" "${sampledir}/${samplename}_2.fastq")
	histpass="${OUT}/${samplename}_histpass_1.fastq.gz"
	unit="pairs"
else
	inputs=("${sampledir}/${samplename}.fastq")
	histpass="${OUT}/${samplename}_histpass.fastq.gz"
	unit="reads"
fi

for f in "${inputs[@]}"; do
	[[ -f "$f" ]] || { echo "Error: input ${f} not found" >&2; exit 1; }
done

# clumpify settings used for all platforms
clumpify_opts=(-Xmx140g t="$threads" dedupe addcount subs=2 k=31 passes=20 groups=150
	usetmpdir=t tmpdir="$tmpdir")

cmd=(clumpify.sh "${clumpify_opts[@]}" in="${inputs[0]}" out="$histpass")
if [[ "$layout" == "PE" ]]; then
	cmd+=(in2="${inputs[1]}" out2="${OUT}/${samplename}_histpass_2.fastq.gz")
fi

if [[ "$dry_run" == true ]]; then
	echo "DRY RUN: nothing is run and no directories are created"
	echo "Inputs found: ${inputs[*]}"
	echo "Would create ${OUT} and run:"
	printf '%q ' "${cmd[@]}"; printf '\n'
	echo "Would write ${OUT}/${samplename}_names.txt"
	echo "Would write ${OUT}/${samplename}_clonehist.txt (totals in ${unit})"
	exit 0
fi

mkdir -p "$OUT"
"${cmd[@]}"

# read names with copies=N annotations
zcat "$histpass" | awk 'NR % 4 == 1' > "${OUT}/${samplename}_names.txt"

# clone-size histogram: clone_size <tab> n_clones (reads without copies= count as 1)
awk '{s=$0; if (match(s, /copies=[0-9]+/)) {sub(/.*copies=/, "", s); print s} else print 1}' \
	"${OUT}/${samplename}_names.txt" | sort -n | uniq -c \
	| awk '{print $2"\t"$1}' | sort -n > "${OUT}/${samplename}_clonehist.txt"

# sanity check: Total must equal the number of input reads (or pairs)
awk -v unit="$unit" '{t+=$1*$2; d+=$2} END {print "Total " unit ":", t; print "Distinct:", d; print "Observed dup pct:", 100*(1-d/t)}' \
	"${OUT}/${samplename}_clonehist.txt"
