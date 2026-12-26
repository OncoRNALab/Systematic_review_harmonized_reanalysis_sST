#!/bin/bash

#SBATCH --job-name=random5P_ExST
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST/duplication_rate/random5P.out
#SBATCH --error=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST/duplication_rate/random5P.err

# For each run: download the full FASTQ, count its read pairs, keep a random subset of
# exactly 5 % of them (rounded up), then delete the full FASTQ and the .sra file.
# Finished runs are skipped, so the job can be resubmitted.

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST/duplication_rate

module purge
module load SRA-Toolkit/3.2.0-gompi-2024a
module load BBMap/39.19-GCC-13.3.0

THREADS=${SLURM_CPUS_PER_TASK:-8}
TMP=$PWD/fasterq_tmp_$SLURM_JOB_ID     # temporary files in the project folder, not in personal scratch
mkdir -p "$TMP"

count_reads() { echo $(( $(wc -l < "$1") / 4 )); }

# run (5 % is calculated from the full FASTQ after download)
# the list is read via channel 3, so prefetch and fasterq-dump cannot swallow it
while read RUN <&3; do
  [ -z "$RUN" ] && continue
  echo "================ $RUN $(date)"

  if [ -s ${RUN}_random5P_1.fastq ] || [ -s ${RUN}_random5P.fastq ]; then
    echo "already done, skipping"
    continue
  fi

  # 1. download
  prefetch "$RUN" --max-size 100G || { echo "ERROR: prefetch failed for $RUN"; continue; }
  fasterq-dump --split-3 --force -e "$THREADS" -t "$TMP" "$RUN" || { echo "ERROR: fasterq-dump failed for $RUN"; continue; }

  # 2. count all pairs and set N to 5 %, rounded up
  if [ -s ${RUN}_1.fastq ]; then FULL=${RUN}_1.fastq; else FULL=${RUN}.fastq; fi
  TOTAL=$(count_reads $FULL)
  N=$(( (TOTAL + 19) / 20 ))
  echo "total pairs: $TOTAL | keeping 5 %: $N"
  echo -e "$RUN\t$TOTAL\t$N" >> random5P_read_counts.tsv

  # 3. random subset
  if [ -s ${RUN}_1.fastq ] && [ -s ${RUN}_2.fastq ]; then
    echo "paired output"
    reformat.sh -Xmx20g \
      in=${RUN}_1.fastq in2=${RUN}_2.fastq \
      out=${RUN}_random5P_1.fastq out2=${RUN}_random5P_2.fastq \
      samplereadstarget=$N sampleseed=1 overwrite=t
    N1=$(count_reads ${RUN}_random5P_1.fastq)
    N2=$(count_reads ${RUN}_random5P_2.fastq)
  elif [ -s ${RUN}.fastq ]; then
    echo "single-file output"
    reformat.sh -Xmx20g \
      in=${RUN}.fastq out=${RUN}_random5P.fastq \
      samplereadstarget=$N sampleseed=1 overwrite=t
    N1=$(count_reads ${RUN}_random5P.fastq)
    N2=$N1
  else
    echo "ERROR: no FASTQ found for $RUN"
    continue
  fi
  echo "check: requested $N | R1 $N1 | R2 $N2"

  # 4. clean up only when the subset is complete
  if [ "$N1" -eq "$N" ] && [ "$N2" -eq "$N" ]; then
    rm -f ${RUN}.fastq ${RUN}_1.fastq ${RUN}_2.fastq
    rm -rf ${RUN}/
    echo "OK: full FASTQ and .sra removed"
  else
    echo "WARNING: read counts do not match, full FASTQ kept for $RUN"
  fi
done 3<< EOF
SRR24208545
SRR24208544
SRR24208547
SRR24208546
EOF

rm -rf "$TMP"
echo "finished $(date)"
