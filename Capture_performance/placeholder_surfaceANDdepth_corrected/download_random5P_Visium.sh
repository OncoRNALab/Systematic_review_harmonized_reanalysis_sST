#!/bin/bash
#SBATCH --job-name=random5P_Visium
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=72:00:00
#SBATCH --nodes=1
#SBATCH --output=random5P_Visium.out
#SBATCH --error=random5P_Visium.err

# -----------------------------------------------------------------------------
# Random 5 % pilot for 10x Genomics Visium datasets (download included).
#
# For each sample in the list at the bottom of this script:
#   1. download the FASTQ archive from the 10x dataset page and unpack it
#      (streamed, so the archive itself is never stored);
#   2. for each lane (each *_R1_*.fastq.gz with its *_R2_* partner): count the
#      read pairs and keep a random 5 % (pairs / 20, rounded down) of R1 + R2
#      together, so the pairs stay in sync;
#   3. append the lane subsets to <sample>_random5P_1.fastq.gz / _2.fastq.gz;
#   4. delete the unpacked FASTQs.
# Index reads (I1, I2) are not used.
#
# Output per sample (in the folder you submit from):
#   <sample>_random5P_1.fastq.gz, <sample>_random5P_2.fastq.gz
#   random5P_read_counts.tsv: sample, lane file, total pairs, pairs kept
# A finished sample is marked "ALL" in that table and skipped on resubmission;
# an unfinished sample is restarted from scratch.
#
# Usage: sbatch download_random5P_Visium.sh   (submit from the folder where the output should go)
# Software: BBMap/reformat.sh 39.19, pigz
# -----------------------------------------------------------------------------

cd "${SLURM_SUBMIT_DIR:-$PWD}"

module purge
module load BBMap/39.19-GCC-13.3.0
module load pigz

COUNTS=random5P_read_counts.tsv
THREADS=${SLURM_CPUS_PER_TASK:-8}

[ -s "$COUNTS" ] || echo -e "sample\tlane_file\ttotal_pairs\tpairs_kept" > "$COUNTS"

count_gz() { echo $(( $(pigz -dc -p "$THREADS" "$1" | wc -l) / 4 )); }

# the sample list is read via channel 3, so wget and other tools cannot swallow it
while IFS=$'\t' read -r SAMPLE URL <&3; do
  [[ -z "$SAMPLE" || "$SAMPLE" == \#* ]] && continue
  echo "================ $SAMPLE $(date)"

  if grep -q -P "^${SAMPLE}\tALL\t" "$COUNTS"; then
    echo "already done, skipping"; continue
  fi

  OUT1=${SAMPLE}_random5P_1.fastq.gz
  OUT2=${SAMPLE}_random5P_2.fastq.gz
  WORK=work_${SAMPLE}

  # unfinished earlier attempt: start this sample again from scratch
  rm -f "$OUT1" "$OUT2"
  grep -v -P "^${SAMPLE}\t" "$COUNTS" > "${COUNTS}.tmp" && mv "${COUNTS}.tmp" "$COUNTS"
  rm -rf "$WORK"; mkdir -p "$WORK"

  # 1. download and unpack (streamed)
  case "$URL" in
    *.tar.gz|*.tgz) TAROPT=-xzf ;;
    *)              TAROPT=-xf  ;;
  esac
  echo "downloading $URL"
  if ! wget -q -O - "$URL" < /dev/null | tar $TAROPT - -C "$WORK"; then
    echo "ERROR: download or unpacking failed for $SAMPLE"; rm -rf "$WORK"; continue
  fi

  mapfile -t R1S < <(find "$WORK" -name "*_R1_*.fastq.gz" | sort)
  if [ "${#R1S[@]}" -eq 0 ]; then
    echo "ERROR: no *_R1_*.fastq.gz files found for $SAMPLE"; rm -rf "$WORK"; continue
  fi
  echo "${#R1S[@]} lane file(s) found"

  # 2. and 3. random 5 % per lane, appended to the sample files
  OK=true; SUM=0
  for R1 in "${R1S[@]}"; do
    R2=${R1/_R1_/_R2_}
    [ -s "$R2" ] || { echo "ERROR: $R2 missing"; OK=false; break; }
    LANE=$(basename "$R1")

    TOTAL=$(count_gz "$R1")
    N=$(( TOTAL / 20 ))
    echo "$LANE: $TOTAL pairs, keeping $N"

    reformat.sh -Xmx20g in="$R1" in2="$R2" \
      out="$WORK/sub_1.fastq.gz" out2="$WORK/sub_2.fastq.gz" \
      samplereadstarget=$N sampleseed=1 overwrite=t < /dev/null
    N1=$(count_gz "$WORK/sub_1.fastq.gz"); N2=$(count_gz "$WORK/sub_2.fastq.gz")
    echo "check: requested $N | R1 $N1 | R2 $N2"
    if [ "$N1" -ne "$N" ] || [ "$N2" -ne "$N" ]; then OK=false; break; fi

    cat "$WORK/sub_1.fastq.gz" >> "$OUT1"
    cat "$WORK/sub_2.fastq.gz" >> "$OUT2"
    echo -e "${SAMPLE}\t${LANE}\t${TOTAL}\t${N}" >> "$COUNTS"
    SUM=$(( SUM + N ))
  done

  # final check and clean-up
  if $OK; then
    T1=$(count_gz "$OUT1"); T2=$(count_gz "$OUT2")
    echo "combined: R1 $T1 | R2 $T2 | expected $SUM"
    if [ "$T1" -eq "$SUM" ] && [ "$T2" -eq "$SUM" ]; then
      TOT_ALL=$(awk -F'\t' -v s="$SAMPLE" '$1==s {t+=$3} END {print t+0}' "$COUNTS")
      echo -e "${SAMPLE}\tALL\t${TOT_ALL}\t${SUM}" >> "$COUNTS"
      rm -rf "$WORK"
      echo "OK: $SAMPLE done, unpacked FASTQs removed"
    else
      echo "WARNING: combined count wrong for $SAMPLE, files kept for inspection"
    fi
  else
    echo "WARNING: $SAMPLE not completed, files kept for inspection"
  fi
done 3<< EOF
MouseBrainAS1	https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/1.1.0/V1_Mouse_Brain_Sagittal_Anterior/V1_Mouse_Brain_Sagittal_Anterior_fastqs.tar
MouseBrainPS1	https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/1.1.0/V1_Mouse_Brain_Sagittal_Posterior/V1_Mouse_Brain_Sagittal_Posterior_fastqs.tar
MouseBrainAS2	https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/1.1.0/V1_Mouse_Brain_Sagittal_Anterior_Section_2/V1_Mouse_Brain_Sagittal_Anterior_Section_2_fastqs.tar
MouseBrainPS2	https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/1.1.0/V1_Mouse_Brain_Sagittal_Posterior_Section_2/V1_Mouse_Brain_Sagittal_Posterior_Section_2_fastqs.tar
EOF

echo "finished $(date)"
