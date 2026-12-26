#!/bin/bash
#PBS -N random5P
#PBS -l nodes=1:ppn=4
#PBS -l mem=32gb
#PBS -l walltime=04:00:00
#PBS -o logs/random5P.out
#PBS -e logs/random5P.err

cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST/validation_umi40
module purge
module load BBMap/39.19-GCC-13.3.0

# run  number_of_pairs
while read RUN N; do
  echo "== $RUN: sampling $N pairs"
  reformat.sh -Xmx24g \
    in=${RUN}_1.fastq in2=${RUN}_2.fastq \
    out=${RUN}_random5P_1.fastq out2=${RUN}_random5P_2.fastq \
    samplereadstarget=$N sampleseed=1 overwrite=t
  echo "check: $(( $(wc -l < ${RUN}_random5P_1.fastq) / 4 )) reads in R1, $(( $(wc -l < ${RUN}_random5P_2.fastq) / 4 )) reads in R2"
done << EOF
SRR28047882 4471594
SRR28047881 5557095
SRR28047880 4871376
EOF

gzip SRR28047880_1.fastq
gzip SRR28047880_2.fastq
gzip SRR28047881_1.fastq
gzip SRR28047881_2.fastq
gzip SRR28047882_1.fastq
gzip SRR28047882_2.fastq