#!/bin/bash

#SBATCH --job-name=random5P_Decoder
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/duplication_rate/random5P.out
#SBATCH --error=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/duplication_rate/random5P.err

# For each run: download the full FASTQ, keep a random subset of exactly N read pairs
# (same N as the old head-based pilot), then delete the full FASTQ and the .sra file.
# Runs whose random5P files already exist are skipped, so the job can be resubmitted.

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/duplication_rate

module purge
module load SRA-Toolkit/3.2.0-gompi-2024a
module load BBMap/39.19-GCC-13.3.0

THREADS=${SLURM_CPUS_PER_TASK:-8}
TMP=$PWD/fasterq_tmp_$SLURM_JOB_ID
mkdir -p "$TMP"

count_reads() { echo $(( $(wc -l < "$1") / 4 )); }

# run  number_of_pairs_to_keep
while read RUN N; do
  [ -z "$RUN" ] && continue
  echo "================ $RUN ($N pairs) $(date)"

  if [ -s ${RUN}_random5P_1.fastq ]; then
    echo "already done, skipping"
    continue
  fi

  # 1. download
  prefetch "$RUN" --max-size 100G || { echo "ERROR: prefetch failed for $RUN"; continue; }
  fasterq-dump --split-3 --force -e "$THREADS" -t "$TMP" "$RUN" || { echo "ERROR: fasterq-dump failed for $RUN"; continue; }

  # 2. random subset (paired or single-end)
  if [ -s ${RUN}_2.fastq ]; then
    reformat.sh -Xmx20g \
      in=${RUN}_1.fastq in2=${RUN}_2.fastq \
      out=${RUN}_random5P_1.fastq out2=${RUN}_random5P_2.fastq \
      samplereadstarget=$N sampleseed=1 overwrite=t
    N1=$(count_reads ${RUN}_random5P_1.fastq)
    N2=$(count_reads ${RUN}_random5P_2.fastq)
  else
    reformat.sh -Xmx20g \
      in=${RUN}_1.fastq out=${RUN}_random5P_1.fastq \
      samplereadstarget=$N sampleseed=1 overwrite=t
    N1=$(count_reads ${RUN}_random5P_1.fastq)
    N2=$N1
  fi
  echo "check: requested $N | R1 $N1 | R2 $N2"

  # 3. clean up only when the subset is complete
  if [ "$N1" -eq "$N" ] && [ "$N2" -eq "$N" ]; then
    rm -f ${RUN}_1.fastq ${RUN}_2.fastq ${RUN}.fastq
    rm -rf ${RUN}/
    echo "OK: full FASTQ and .sra removed"
  else
    echo "WARNING: read counts do not match, full FASTQ kept for $RUN"
  fi
done << EOF
SRR25213402 7724223
SRR25213401 12840932
SRR25213400 9806971
SRR25213398 17417914
SRR25213392 12495000
SRR26923744 3800000
SRR26436522 1616734
SRR26436521 9019837
EOF

rm -rf "$TMP"
echo "finished $(date)"
