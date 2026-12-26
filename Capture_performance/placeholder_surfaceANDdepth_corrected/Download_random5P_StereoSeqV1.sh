#!/bin/bash

#PBS -N random_pilot_stereo
#PBS -l mem=16gb
#PBS -l walltime=72:00:00
#PBS -l nodes=1:ppn=8
#PBS -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/duplication_rate/download_random_pilot.out
#PBS -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/duplication_rate/download_random_pilot.err

# Random pilot for Stereo-seq: for every read 1 file in pilot_read_counts.tsv, stream
# read 1 AND read 2 from CNGB and keep a random fraction of the reads (the fraction
# listed for that file, e.g. 0.05). Nothing but the subset is written to disk.
#
# Pairs stay in sync because seqtk sample, given the same seed and fraction, picks the
# same read positions in both files. This is checked afterwards: both files must have
# the same number of reads and the same first and last read names.
#
# Output: random_pilot_fastq/ with the same file names as pilot_fastq/, and
# random_pilot_read_counts.tsv with the same columns as pilot_read_counts.tsv,
# so merge_pilot_fastq.sh works after changing two lines (see the end of this file).
# Files that are already finished are skipped, so the job can be resubmitted.

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/duplication_rate || exit 1

module purge
module load seqtk/1.4-GCC-13.3.0
module load pigz
command -v seqtk >/dev/null || { echo "ERROR: seqtk not found (check: ml spider seqtk)" >&2; exit 1; }

metadata="metadata_CNP0001543_experiment.tsv"
in_counts="pilot_read_counts.tsv"          # old head-based table: used for the file list and fractions
outdir="random_pilot_fastq"
out_counts="random_pilot_read_counts.tsv"
seed=11
max_jobs=3                                  # pairs at a time (each pair = 2 downloads)

mkdir -p "$outdir"
[ -s "$out_counts" ] || printf 'sample_name\tcnr_accession\tfile_name\tfraction\treads_in_file\tcount_source\treads_requested\treads_obtained\n' > "$out_counts"

if command -v pigz >/dev/null 2>&1; then compress=(pigz -1 -p 2); else compress=(gzip -1); fi

# read 1 name -> read 2 name
to_read2() { sed -E 's/([._]R?)1(\.f(ast)?q(\.gz)?)$/\12\2/' <<< "$1"; }
# read name without /1, /2 or anything after the first space
read_id() { sed -E 's/[[:space:]].*$//; s#/[12]$##' <<< "$1"; }
count_gz() { echo $(( $(gzip -dc "$1" | wc -l) / 4 )); }

stream_sample() {   # url fraction outfile
    wget -q -O - "$1" | gzip -dc 2>/dev/null | seqtk sample -s "$seed" - "$2" | "${compress[@]}" > "$3"
}

process_pair() {
    local sample="$1" cnr="$2" out1="$3" fraction="$4" url1="$5" url2a="$6" url2b="$7"
    local out2 t1 t2 url2 n1 n2
    out2="$(to_read2 "$out1")"
    t1="${outdir}/${out1}"; t2="${outdir}/${out2}"

    if wget -q --spider "$url2a"; then url2="$url2a"
    elif [ -n "$url2b" ] && wget -q --spider "$url2b"; then url2="$url2b"
    else echo "Error: read 2 not found on server for ${out1}: ${url2a}" >&2; return 1; fi

    echo "Streaming random ${fraction} of ${out1} and ${out2}"
    stream_sample "$url1" "$fraction" "${t1}.part" &
    stream_sample "$url2" "$fraction" "${t2}.part" &
    wait

    n1=$(count_gz "${t1}.part"); n2=$(count_gz "${t2}.part")
    if [ "$n1" -eq 0 ] || [ "$n1" -ne "$n2" ]; then
        echo "Error: ${out1} has ${n1} reads, ${out2} has ${n2}; removed" >&2
        rm -f "${t1}.part" "${t2}.part"; return 1
    fi

    local f1 f2 l1 l2
    f1=$(read_id "$(gzip -dc "${t1}.part" | head -n 1)")
    f2=$(read_id "$(gzip -dc "${t2}.part" | head -n 1)")
    l1=$(read_id "$(gzip -dc "${t1}.part" | tail -n 4 | head -n 1)")
    l2=$(read_id "$(gzip -dc "${t2}.part" | tail -n 4 | head -n 1)")
    if [ "$f1" != "$f2" ] || [ "$l1" != "$l2" ]; then
        echo "Error: read names differ for ${out1} (first: ${f1} vs ${f2}; last: ${l1} vs ${l2}); removed" >&2
        rm -f "${t1}.part" "${t2}.part"; return 1
    fi

    mv "${t1}.part" "$t1"; mv "${t2}.part" "$t2"
    (
        flock -x 200
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$cnr" "$out1" "$fraction" "NA" "random_seqtk" "NA" "$n1" >> "$out_counts"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$cnr" "$out2" "$fraction" "NA" "random_seqtk" "NA" "$n2" >> "$out_counts"
    ) 200>"${out_counts}.lock"
    echo "Done: ${out1} + ${out2} | ${n1} pairs"
}

# every read 1 row of the old pilot table
while IFS=$'\t' read -r sample cnr out1 fraction total src requested obtained; do
    [[ "$out1" =~ [._]R?1\.f(ast)?q(\.gz)?$ ]] || continue
    out1="${out1%.gz}.gz"                                   # output is always gzipped
    out2="$(to_read2 "$out1")"
    if [ -s "${outdir}/${out1}" ] && [ -s "${outdir}/${out2}" ]; then
        echo "already done: ${out1}"; continue
    fi

    # CNGB directory from the metadata row of the read 1 file
    url1=$(awk -F'\t' -v o="$out1" '$3 "_" $5 "_" $16 == o {
               print "http://ftp.cngb.org/pub/CNSA/data3/" $1 "/" $2 "/" $4 "/" $5 "/" $16; exit }' "$metadata")
    [ -z "$url1" ] && { echo "Error: no metadata row found for ${out1}" >&2; continue; }
    name2="$(to_read2 "${url1##*/}")"
    url2a="${url1%/*}/${name2}"
    url2b=""; [[ "$name2" == trim_* ]] && url2b="${url1%/*}/${name2#trim_}"

    while [ "$(jobs -rp | wc -l)" -ge "$max_jobs" ]; do sleep 5; done
    process_pair "$sample" "$cnr" "$out1" "$fraction" "$url1" "$url2a" "$url2b" &
done < <(awk -F'\t' 'NR > 1' "$in_counts")

wait
rm -f "${out_counts}.lock"
echo "Finished $(date)"

# To merge the random pilots per sample, open merge_pilot_fastq.sh and change:
#   the input folder:  pilot_fastq            -> random_pilot_fastq
#   the counts table:  pilot_read_counts.tsv  -> random_pilot_read_counts.tsv
# and give it another output folder (e.g. merged_random_fastq) so the old merge is kept.
