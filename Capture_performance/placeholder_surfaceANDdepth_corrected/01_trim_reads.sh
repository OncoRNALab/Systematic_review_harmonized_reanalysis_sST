#!/bin/bash
#SBATCH --job-name=trim_reads
#SBATCH --mem=20G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=36:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# -----------------------------------------------------------------------------
# Step 1 of the UMI40 pipeline: trim all reads to a fixed length.
#
# Low-quality bases at the 3' end of reads can make true duplicates look
# different during deduplication. All reads are therefore cut to the same
# length before the clone-size histogram is built. By default reads are cut to
# 120 nt (the first 80 % of a 150 nt read); read 1 and read 2 can be given
# different lengths. Reads already shorter than the length are left as they
# are. In paired-end mode a pair is kept only if both mates pass
# (cutadapt --pair-filter=both).
#
# Input   <sampledir>/<samplename>_1.fastq[.gz] and _2.fastq[.gz]   (PE)
#         (_R1/_R2 naming is also recognized)
#         <sampledir>/<samplename>.fastq[.gz]                        (SE)
# Output  <sampledir>/clumpout_<samplename>/<samplename>_temptrim_1.fastq, _2.fastq
#         or <samplename>_temptrim.fastq (SE)
#
# Usage   mkdir -p logs
#         sbatch 01_trim_reads.sh <samplename> <sampledir> <SE|PE> [length_R1] [length_R2]
#           length_R1  length to keep for read 1 (or the single read), default 120
#           length_R2  length to keep for read 2, default: same as length_R1
# Example sbatch 01_trim_reads.sh SRR28047882_random5P . PE 120        (both reads 120 nt)
#         sbatch 01_trim_reads.sh MouseBrainAS1_random5P . PE 22 72    (R1 22 nt, R2 72 nt)
#
# Software: cutadapt 4.9 (Martin, 2011)
# -----------------------------------------------------------------------------

module purge
module load cutadapt/4.9-GCCcore-12.3.0

set -euo pipefail

usage="usage: sbatch $0 <samplename> <sampledir> <SE|PE> [length_R1, default 120] [length_R2, default length_R1]"
samplename="${1:?$usage}"
sampledir="${2:?$usage}"
layout="${3:?$usage}"
length_r1="${4:-120}"
length_r2="${5:-$length_r1}"
threads="${SLURM_CPUS_PER_TASK:-4}"

case "$layout" in
	SE|PE) ;;
	*) echo "Error: read layout must be SE or PE, got '${layout}'" >&2; exit 1 ;;
esac

# find an input file, gzipped or not, with _1/_R1 or _2/_R2 naming
find_input() {   # find_input <suffix...>
	local s ext
	for s in "$@"; do
		for ext in fastq fastq.gz fq fq.gz; do
			if [[ -f "${sampledir}/${samplename}${s}.${ext}" ]]; then
				echo "${sampledir}/${samplename}${s}.${ext}"; return 0
			fi
		done
	done
	return 1
}

outdir="${sampledir}/clumpout_${samplename}"
mkdir -p "$outdir"

if [[ "$layout" == "PE" ]]; then
	in1=$(find_input _1 _R1) || { echo "Error: no read 1 file for ${samplename} in ${sampledir}" >&2; exit 1; }
	in2=$(find_input _2 _R2) || { echo "Error: no read 2 file for ${samplename} in ${sampledir}" >&2; exit 1; }
	echo "Trimming ${in1} to ${length_r1} nt and ${in2} to ${length_r2} nt"
	cutadapt -j "$threads" --pair-filter=both -l "$length_r1" -L "$length_r2" \
		-o "${outdir}/${samplename}_temptrim_1.fastq" \
		-p "${outdir}/${samplename}_temptrim_2.fastq" \
		"$in1" "$in2"
else
	in1=$(find_input "") || { echo "Error: no FASTQ file for ${samplename} in ${sampledir}" >&2; exit 1; }
	echo "Trimming ${in1} to ${length_r1} nt"
	cutadapt -j "$threads" -l "$length_r1" \
		-o "${outdir}/${samplename}_temptrim.fastq" \
		"$in1"
fi

echo "Done: trimmed reads in ${outdir}"
