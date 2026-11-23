#!/usr/bin/env bash
# Run STAR, one paired-end FastP sample at a time.
# Usage: ./run_star_alignment.sh [project_directory] [genome_directory]

set -uo pipefail

usage() {
    cat <<'EOF'
Usage: run_star_alignment.sh [project_directory] [genome_directory]

Defaults:
  project_directory  .
  genome_directory   /home/hbp/Documents/rna_seq/alignment/genomeDir

The script finds FastP paired reads named *_read1.fastq.gz and
*_read2.fastq.gz. STAR output is written to fastp_output/aligned_results/.
Completed alignments are skipped, and only one STAR job runs at a time.

Optional environment variables:
  STAR_THREADS=12             Threads used by the single STAR process
  STAR_SORT_RAM=30000000000   RAM bytes available to STAR BAM sorting
  DRY_RUN=1                   Print commands without changing files
EOF
}

if [[ ${1:-} == -h || ${1:-} == --help || ${1:-} == help ]]; then
    usage
    exit 0
fi

project_dir=${1:-.}
genome_dir=${2:-/home/hbp/Documents/rna_seq/alignment/genomeDir}
star_threads=${STAR_THREADS:-12}
star_sort_ram=${STAR_SORT_RAM:-30000000000}

if [[ ! -d $project_dir ]]; then
    echo "Error: project directory not found: $project_dir" >&2
    exit 2
fi
project_dir=$(cd "$project_dir" && pwd)

if [[ ! -d $genome_dir ]]; then
    echo "Error: STAR genome directory not found: $genome_dir" >&2
    exit 2
fi
genome_dir=$(cd "$genome_dir" && pwd)

if [[ ${DRY_RUN:-0} != 1 ]] && ! command -v STAR >/dev/null 2>&1; then
    echo "Error: 'STAR' is not available on PATH." >&2
    exit 127
fi

run() {
    if [[ ${DRY_RUN:-0} == 1 ]]; then
        printf 'DRY RUN:'; printf ' %q' "$@"; printf '\n'
    else
        "$@"
    fi
}

progress_bar() {
    local completed=$1 total=$2 width=30 filled empty percent done_bar left_bar
    percent=$(( completed * 100 / total ))
    filled=$(( completed * width / total ))
    empty=$(( width - filled ))
    printf -v done_bar '%*s' "$filled" ''
    printf -v left_bar '%*s' "$empty" ''
    done_bar=${done_bar// /#}
    left_bar=${left_bar// /-}
    printf '[%s%s] %3d%% (%d/%d samples)\n' \
        "$done_bar" "$left_bar" "$percent" "$completed" "$total"
}

alignment_done() {
    local out_dir=$1
    [[ -s "$out_dir/Aligned.sortedByCoord.out.bam" &&
       -f "$out_dir/Log.final.out" &&
       -f "$out_dir/ReadsPerGene.out.tab" &&
       -f "$out_dir/SJ.out.tab" ]]
}

declare -a r1_files=() r2_files=()
while IFS= read -r -d '' r1; do
    r2="${r1%_read1.fastq.gz}_read2.fastq.gz"
    if [[ -s $r2 ]]; then
        r1_files+=("$r1")
        r2_files+=("$r2")
    else
        echo "Warning: readable R2 mate not found for $r1" >&2
    fi
done < <(find "$project_dir" -type f -path '*/fastp_output/*_read1.fastq.gz' -print0 | sort -z)

samples=${#r1_files[@]}
if (( samples == 0 )); then
    echo 'No paired FastP output reads found.' >&2
    exit 1
fi

for ((i = 0; i < samples; i++)); do
    r1=${r1_files[i]}
    r2=${r2_files[i]}
    sample_dir=$(dirname "$(dirname "$r1")")
    sample_id=$(basename "$sample_dir")
    out_dir="$(dirname "$r1")/aligned_results"

    printf '\nSample %d of %d: %s\n' "$((i + 1))" "$samples" "${r1#"$project_dir"/}"
    progress_bar "$i" "$samples"
    if alignment_done "$out_dir"; then
        echo '  STAR: skipped (complete alignment found)'
    else
        [[ ${DRY_RUN:-0} == 1 ]] || mkdir -p "$out_dir"
        echo "  STAR: running sequential alignment for $sample_id"
        run STAR --runThreadN "$star_threads" --genomeDir "$genome_dir" \
            --readFilesIn "$r1" "$r2" --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --limitBAMsortRAM "$star_sort_ram" --quantMode GeneCounts \
            --twopassMode Basic --outFileNamePrefix "$out_dir/"
    fi
    progress_bar "$((i + 1))" "$samples"
done

echo "Finished checking $samples alignment sample(s)."
