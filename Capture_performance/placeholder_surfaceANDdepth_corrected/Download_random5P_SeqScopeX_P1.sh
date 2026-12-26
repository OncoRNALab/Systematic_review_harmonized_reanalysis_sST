#!/bin/bash

#SBATCH --job-name=random5P_SeqScopeX_88
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-Scope-X/duplication_rate/random5P_GSM9460488.out
#SBATCH --error=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-Scope-X/duplication_rate/random5P_GSM9460488.err

# For each of the 4 runs of GSM9460488: download the full FASTQ, keep a random 5 % of its read pairs
# (N = pairs / 20, rounded down, as in the old head-based pilot), append that subset to
# GSM9460488_random5P_1.fastq / _2.fastq, then delete the full FASTQ and the .sra file.
# Finished runs are listed in random5P_read_counts.tsv and skipped on resubmission,
# so nothing is appended twice.

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-Scope-X/duplication_rate

module purge
module load SRA-Toolkit/3.2.0-gompi-2024a
module load BBMap/39.19-GCC-13.3.0

THREADS=${SLURM_CPUS_PER_TASK:-8}
TMP=$PWD/fasterq_tmp_$SLURM_JOB_ID     # temporary files in the project folder, not in personal scratch
mkdir -p "$TMP"

OUT1=GSM9460488_random5P_1.fastq
OUT2=GSM9460488_random5P_2.fastq
COUNTS=random5P_read_counts_GSM9460488.tsv

count_reads() { echo $(( $(wc -l < "$1") / 4 )); }

# fresh start: no runs finished yet, so remove any old combined output
if [ ! -s "$COUNTS" ]; then
  rm -f "$OUT1" "$OUT2"
  echo -e "run\ttotal_pairs\tpairs_kept" > "$COUNTS"
fi

# the list is read via channel 3, so prefetch and fasterq-dump cannot swallow it
while read RUN <&3; do
  [ -z "$RUN" ] && continue
  echo "================ $RUN $(date)"

  if grep -q "^${RUN}\b" "$COUNTS"; then
    echo "already done, skipping"
    continue
  fi

  # 1. download
  prefetch "$RUN" --max-size 200G || { echo "ERROR: prefetch failed for $RUN"; continue; }
  fasterq-dump --split-3 --force -e "$THREADS" -t "$TMP" "$RUN" || { echo "ERROR: fasterq-dump failed for $RUN"; continue; }
  if [ ! -s ${RUN}_1.fastq ] || [ ! -s ${RUN}_2.fastq ]; then
    echo "ERROR: ${RUN}_1.fastq or ${RUN}_2.fastq missing"
    continue
  fi

  # 2. 5 % of this run, rounded down (same rule as the old pilot)
  TOTAL=$(count_reads ${RUN}_1.fastq)
  N=$(( TOTAL / 20 ))
  echo "total pairs: $TOTAL | keeping 5 %: $N"

  # 3. random subset of this run
  reformat.sh -Xmx20g \
    in=${RUN}_1.fastq in2=${RUN}_2.fastq \
    out=${RUN}_random5P_1.fastq out2=${RUN}_random5P_2.fastq \
    samplereadstarget=$N sampleseed=1 overwrite=t
  N1=$(count_reads ${RUN}_random5P_1.fastq)
  N2=$(count_reads ${RUN}_random5P_2.fastq)
  echo "check: requested $N | R1 $N1 | R2 $N2"

  # 4. append to the combined GSM9460488 files, record the run, clean up
  if [ "$N1" -eq "$N" ] && [ "$N2" -eq "$N" ]; then
    cat ${RUN}_random5P_1.fastq >> "$OUT1"
    cat ${RUN}_random5P_2.fastq >> "$OUT2"
    echo -e "${RUN}\t${TOTAL}\t${N}" >> "$COUNTS"
    rm -f ${RUN}_1.fastq ${RUN}_2.fastq ${RUN}.fastq ${RUN}_random5P_1.fastq ${RUN}_random5P_2.fastq
    rm -rf ${RUN}/
    echo "OK: appended to GSM9460488_random5P, full FASTQ and .sra removed"
  else
    echo "WARNING: read counts do not match, full FASTQ kept for $RUN"
  fi
done 3<< EOF
SRR36871373
SRR36871374
SRR36871375
SRR36871376
EOF

rm -rf "$TMP"

# final check of the combined files
EXPECTED=38157541      # 5 % of GSM9460488, as in the old pilot
T1=$(count_reads "$OUT1")
T2=$(count_reads "$OUT2")
echo "combined: R1 $T1 | R2 $T2 | expected $EXPECTED"
if [ "$T1" -eq "$EXPECTED" ] && [ "$T2" -eq "$EXPECTED" ]; then
  echo "OK: combined random5P files are complete"
else
  echo "NOTE: combined count differs from $EXPECTED (check random5P_read_counts.tsv for missing runs)"
fi
echo "finished $(date)"
