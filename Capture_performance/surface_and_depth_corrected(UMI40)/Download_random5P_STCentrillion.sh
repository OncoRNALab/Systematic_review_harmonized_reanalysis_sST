#!/bin/bash

#SBATCH --job-name=random_STCentrillion
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/duplication_rate/random5P.out
#SBATCH --error=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/duplication_rate/random5P.err

# GSM8673819 = two lanes (SRR31654140, SRR31654144).
# Goal: exactly TARGET read pairs in total, split over the two lanes in proportion to
# their size, each lane sampled at random (not the first reads), then merged into
# GSM8673819_random5P_1.fastq / _2.fastq. Full FASTQs and .sra files are deleted
# only after the merged files are complete.

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/duplication_rate

module purge
module load SRA-Toolkit/3.2.0-gompi-2024a
module load BBMap/39.19-GCC-13.3.0

TARGET=349508887          # read pairs in total (4 lines per read)
L1=SRR31654140
L2=SRR31654144
OUT1=GSM8673819_random5P_1.fastq
OUT2=GSM8673819_random5P_2.fastq

THREADS=${SLURM_CPUS_PER_TASK:-8}
TMP=$PWD/fasterq_tmp_$SLURM_JOB_ID     # temporary files in the project folder, not in personal scratch
mkdir -p "$TMP"

count_reads() { echo $(( $(wc -l < "$1") / 4 )); }

# 1. download both lanes (skipped if the full FASTQs are already there)
for RUN in $L1 $L2; do
  echo "================ download $RUN $(date)"
  if [ -s ${RUN}_1.fastq ] && [ -s ${RUN}_2.fastq ]; then
    echo "full FASTQ already present"
    continue
  fi
  prefetch "$RUN" --max-size 200G < /dev/null || { echo "ERROR: prefetch failed for $RUN"; exit 1; }
  fasterq-dump --split-3 --force -e "$THREADS" -t "$TMP" "$RUN" < /dev/null || { echo "ERROR: fasterq-dump failed for $RUN"; exit 1; }
done
rm -rf "$TMP"

# 2. count pairs per lane and split TARGET proportionally
C1=$(count_reads ${L1}_1.fastq)
C2=$(count_reads ${L2}_1.fastq)
N1=$(( TARGET * C1 / (C1 + C2) ))
N2=$(( TARGET - N1 ))
echo "lane $L1: $C1 pairs, keeping $N1"
echo "lane $L2: $C2 pairs, keeping $N2"
echo "total: $((C1 + C2)) pairs, keeping $TARGET ($(awk -v t=$TARGET -v a=$((C1 + C2)) 'BEGIN {printf "%.2f", 100*t/a}') %)"
if [ "$N1" -gt "$C1" ] || [ "$N2" -gt "$C2" ]; then
  echo "ERROR: a lane has fewer pairs than requested"; exit 1
fi

# 3. random subset per lane
for pair in "$L1 $N1" "$L2 $N2"; do
  set -- $pair; RUN=$1; N=$2
  echo "================ sampling $RUN ($N pairs) $(date)"
  reformat.sh -Xmx20g \
    in=${RUN}_1.fastq in2=${RUN}_2.fastq \
    out=${RUN}_random_1.fastq out2=${RUN}_random_2.fastq \
    samplereadstarget=$N sampleseed=1 overwrite=t < /dev/null
  echo "check $RUN: requested $N | R1 $(count_reads ${RUN}_random_1.fastq) | R2 $(count_reads ${RUN}_random_2.fastq)"
done

# 4. merge, same lane order for both mates
cat ${L1}_random_1.fastq ${L2}_random_1.fastq > "$OUT1"
cat ${L1}_random_2.fastq ${L2}_random_2.fastq > "$OUT2"
T1=$(count_reads "$OUT1")
T2=$(count_reads "$OUT2")
echo "combined: R1 $T1 | R2 $T2 | expected $TARGET"

# 5. clean up only when the merged files are complete
if [ "$T1" -eq "$TARGET" ] && [ "$T2" -eq "$TARGET" ]; then
  rm -f ${L1}_random_?.fastq ${L2}_random_?.fastq
  rm -f ${L1}_1.fastq ${L1}_2.fastq ${L2}_1.fastq ${L2}_2.fastq
  rm -rf ${L1}/ ${L2}/
  echo "OK: merged files complete, full FASTQs and .sra removed"
else
  echo "WARNING: merged count differs from $TARGET, all files kept"
fi
echo "finished $(date)"
