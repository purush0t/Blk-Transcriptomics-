#!/usr/bin/env bash
# Run STAR alignment sequentially for every FastP paired-end sample.
#
# Strategy (from STAR_cmd2): STAR --outSAMtype BAM Unsorted + samtools sort
# (-m 1G by default) + samtools index.  STAR's BAM sorting is skipped, which is
# what filled the disk previously (66 GB of _STARtmp/BAMsort chunks).
#
# Disk saving: by default the unsorted BAM is streamed directly into
# samtools sort, so the large intermediate BAM is never written to disk.
# Set SORT_MODE=file to keep an intermediate _Aligned.out.bam exactly as in
# STAR_cmd2 (it is deleted after a successful sort either way).
#
# Usage: ./run_star_alignment_lowmem.sh [project_directory] [genome_directory]
#
# Optional environment variables (defaults are memory-safe for ~59-64 GB RAM):
#   STAR_THREADS=8       threads for STAR
#   SORT_THREADS=4       threads for samtools sort/index
#   SORT_RAM=1G          max RAM per samtools sort thread
#   SORT_MODE=stream     stream=default, file=write unsorted BAM first
#   MIN_FREE_GB=20       stop if free disk space drops below this (GiB)
#   STAR_MEM_GB=36       assumed STAR RSS for the preflight memory check
#   DRY_RUN=1            print commands without running them

set -uo pipefail

usage() {
    cat <<'EOF'
Usage: run_star_alignment_lowmem.sh [project_directory] [genome_directory]

Defaults:
  project_directory  .
  genome_directory   /home/hbp/Documents/rna_seq/alignment/genomeDir
  STAR_THREADS=8, SORT_THREADS=4, SORT_RAM=1G, MIN_FREE_GB=20

Finds *_read1.fastq.gz / *_read2.fastq.gz pairs below the project directory,
aligns them one at a time and writes results to each sample's
fastp_output/aligned_results/ directory.

Outputs per sample:
  <sample>_Aligned.sortedByCoord.out.bam (+ .bai)
  <sample>_Log.final.out, <sample>_ReadsPerGene.out.tab, <sample>_SJ.out.tab

Logs:
  alignment_status.log          one SUCCESS/FAILED/SKIPPED line per sample
  alignment_logs/<sample>.*     STAR, sort and index stderr per sample
EOF
}

if [[ ${1:-} == -h || ${1:-} == --help || ${1:-} == help ]]; then
    usage
    exit 0
fi

project_dir=${1:-.}
genome_dir=${2:-/home/hbp/Documents/rna_seq/alignment/genomeDir}
star_threads=${STAR_THREADS:-8}
sort_threads=${SORT_THREADS:-4}
sort_ram=${SORT_RAM:-1G}
sort_mode=${SORT_MODE:-stream}
min_free_gb=${MIN_FREE_GB:-20}

case $sort_mode in
    stream|file) ;;
    *) echo "Error: SORT_MODE must be 'stream' or 'file'." >&2; exit 2 ;;
esac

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

if [[ ${DRY_RUN:-0} != 1 ]]; then
    for tool in STAR samtools; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            echo "Error: '$tool' is not available on PATH." >&2
            exit 127
        fi
    done
fi

# STAR and samtools sort run at the same time, so their memory adds up.
# Refuse to start when the estimated peak would exhaust RAM (this is what
# OOM-killed STAR on this machine with the old 12/12/2G defaults).
if [[ ${DRY_RUN:-0} != 1 && -r /proc/meminfo ]]; then
    star_mem_gb=${STAR_MEM_GB:-36}
    sort_ram_mb=${sort_ram%[GgMmKk]}
    case $sort_ram in
        *[Gg]) sort_ram_mb=$(( sort_ram_mb * 1024 )) ;;
        *[Kk]) sort_ram_mb=$(( sort_ram_mb / 1024 )) ;;
    esac
    avail_gb=$(awk '/MemAvailable/ { print int($2 / 1024 / 1024) }' /proc/meminfo)
    peak_gb=$(( star_mem_gb + (sort_threads * sort_ram_mb + 1023) / 1024 ))
    if (( peak_gb + 4 > avail_gb )); then
        echo "Error: estimated peak memory ${peak_gb} GiB (STAR ~${star_mem_gb} GiB + sort ${sort_threads}x${sort_ram})" >&2
        echo "       exceeds available RAM ${avail_gb} GiB (4 GiB safety margin)." >&2
        echo "       Lower SORT_THREADS/SORT_RAM or STAR_THREADS (e.g. 8/4/1G)." >&2
        exit 2
    fi
    echo "Memory preflight: ~${peak_gb} GiB peak vs ${avail_gb} GiB available"
fi

status_log=$project_dir/alignment_status.log
log_dir=$project_dir/alignment_logs
if [[ ${DRY_RUN:-0} != 1 ]]; then
    mkdir -p "$log_dir"
    {
        printf '# STAR alignment status log\n'
        printf '# started   : %s\n' "$(date -Is)"
        printf '# project   : %s\n' "$project_dir"
        printf '# genome    : %s\n' "$genome_dir"
        printf '# config    : STAR=%s threads, sort=%s threads, sort RAM=%s, mode=%s\n' \
            "$star_threads" "$sort_threads" "$sort_ram" "$sort_mode"
        printf '# SAMPLE\tGROUP\tSTATUS\tMAPPED_READS\tSORTED_BAM_BYTES\tELAPSED_SEC\n'
    } > "$status_log"
fi

log_status() {
    local fmt='%s\n'
    if [[ ${1:-} == -e ]]; then
        fmt='%b\n'
        shift
    fi
    printf "$fmt" "$*" | tee -a "$status_log"
}

free_disk_gb() {
    df -Pk "$project_dir" | awk 'NR == 2 { print int($4 / 1024 / 1024) }'
}

# Sets VERIFY_MAPPED and VERIFY_BYTES on success.
verify_alignment() {
    local prefix=$1
    local sorted="${prefix}Aligned.sortedByCoord.out.bam"
    VERIFY_MAPPED=''
    VERIFY_BYTES=''

    [[ -s ${prefix}Log.final.out ]] || return 1
    [[ -s ${prefix}ReadsPerGene.out.tab ]] || return 1
    [[ -s ${prefix}SJ.out.tab ]] || return 1
    [[ -s $sorted ]] || return 1
    samtools quickcheck -v "$sorted" >/dev/null 2>&1 || return 1

    local mapped
    mapped=$(samtools idxstats "$sorted" 2>/dev/null |
        awk -F '\t' '($3 + 0) > 0 { total += $3 } END { print total + 0 }')
    [[ $mapped =~ ^[0-9]+$ && $mapped -gt 0 ]] || return 1

    VERIFY_MAPPED=$mapped
    VERIFY_BYTES=$(stat -c %s "$sorted")
    return 0
}

declare -a r1_files=() r2_files=()
while IFS= read -r -d '' r1; do
    r2=${r1%_read1.fastq.gz}_read2.fastq.gz
    if [[ -s $r2 ]]; then
        r1_files+=("$r1")
        r2_files+=("$r2")
    else
        echo "Warning: R2 mate not found for $r1" >&2
    fi
done < <(find "$project_dir" -type f -name '*_read1.fastq.gz' \
    -not -path '*/aligned_results/*' -print0 | sort -z)

samples=${#r1_files[@]}
if (( samples == 0 )); then
    echo 'No paired FastP reads found.' >&2
    exit 1
fi

echo "Found $samples sample(s). Results: <sample>/fastp_output/aligned_results/"
echo "Status log: $status_log"
echo "Free disk at start: $(free_disk_gb) GiB"

succeeded=0
skipped=0
failed=0
declare -a failed_samples=()

for ((i = 0; i < samples; i++)); do
    r1=${r1_files[i]}
    r2=${r2_files[i]}
    sample=$(basename "$r1" _read1.fastq.gz)
    group=$(basename "$(dirname "$(dirname "$(dirname "$r1")")")")
    out_dir=$(dirname "$r1")/aligned_results
    prefix=$out_dir/${sample}_
    unsorted=${prefix}Aligned.out.bam
    sorted=${prefix}Aligned.sortedByCoord.out.bam
    sort_tmp=$out_dir/.sort_tmp_${sample}

    printf '\n[%d/%d] %s (%s)\n' "$((i + 1))" "$samples" "$sample" "$group"

    if [[ ${DRY_RUN:-0} == 1 ]]; then
        printf 'DRY RUN: mkdir -p %q\n' "$out_dir"
        printf 'DRY RUN: STAR --runThreadN %q --genomeDir %q --readFilesIn %q %q --readFilesCommand zcat --outSAMtype BAM Unsorted %s--quantMode GeneCounts --twopassMode Basic --outFileNamePrefix %q\n' \
            "$star_threads" "$genome_dir" "$r1" "$r2" \
            "$([[ $sort_mode == stream ]] && echo '--outStd BAM_Unsorted ')" "$prefix"
        printf 'DRY RUN: samtools sort -@ %q -m %q -T %q -o %q -\n' \
            "$sort_threads" "$sort_ram" "$sort_tmp" "$sorted"
        printf 'DRY RUN: samtools index -@ %q %q\n' "$sort_threads" "$sorted"
        continue
    fi

    mkdir -p "$out_dir"

    if verify_alignment "$prefix"; then
        echo '  complete alignment found - skipping'
        log_status -e "${sample}\t${group}\tSKIPPED\t${VERIFY_MAPPED}\t${VERIFY_BYTES}\t0"
        ((skipped++))
        continue
    fi

    # A previous attempt may have left partial/empty files behind.
    rm -f "$unsorted" "$sorted" "${sorted}.bai" "${sorted%.bam}.bai"
    rm -rf "$sort_tmp" "$out_dir/_STARtmp" "$out_dir/_STARgenome" "$out_dir/_STARpass1" \
        "${prefix}_STARtmp" "${prefix}_STARgenome" "${prefix}_STARpass1"
    mkdir -p "$sort_tmp"

    free_gb=$(free_disk_gb)
    if (( free_gb < min_free_gb )); then
        echo "  ERROR: only ${free_gb} GiB free (need >= ${min_free_gb} GiB)" >&2
        log_status -e "${sample}\t${group}\tFAILED\t0\t0\t0\tinsufficient_disk_${free_gb}GiB"
        rm -rf "$sort_tmp"
        ((failed++))
        failed_samples+=("$sample")
        continue
    fi
    echo "  STAR + sort starting (${free_gb} GiB free)"

    start_ts=$(date +%s)
    star_cmd=(STAR --runThreadN "$star_threads" --genomeDir "$genome_dir"
        --readFilesIn "$r1" "$r2" --readFilesCommand zcat
        --outSAMtype BAM Unsorted)
    if [[ $sort_mode == stream ]]; then
        star_cmd+=(--outStd BAM_Unsorted)
    fi
    star_cmd+=(--quantMode GeneCounts --twopassMode Basic
        --outFileNamePrefix "$prefix")

    if [[ $sort_mode == stream ]]; then
        if "${star_cmd[@]}" 2>"$log_dir/${sample}.star.stderr.log" |
            samtools sort -@ "$sort_threads" -m "$sort_ram" \
                -T "$sort_tmp/tmp" -o "$sorted" - \
                2>"$log_dir/${sample}.sort.stderr.log"; then
            pipeline_ok=1
        else
            pipeline_ok=0
        fi
    else
        if "${star_cmd[@]}" >"$log_dir/${sample}.star.stdout.log" \
            2>"$log_dir/${sample}.star.stderr.log"; then
            if samtools sort -@ "$sort_threads" -m "$sort_ram" \
                -T "$sort_tmp/tmp" -o "$sorted" "$unsorted" \
                2>"$log_dir/${sample}.sort.stderr.log"; then
                pipeline_ok=1
            else
                pipeline_ok=0
            fi
        else
            pipeline_ok=0
        fi
    fi

    if (( pipeline_ok )); then
        if ! samtools index -@ "$sort_threads" "$sorted" \
            2>"$log_dir/${sample}.index.stderr.log"; then
            pipeline_ok=0
        fi
    fi
    elapsed=$(( $(date +%s) - start_ts ))

    if (( pipeline_ok )) && verify_alignment "$prefix"; then
        echo "  SUCCESS: $(printf '%d' "$VERIFY_MAPPED") mapped reads, $(printf '%d' "$VERIFY_BYTES") byte BAM, ${elapsed}s"
        log_status -e "${sample}\t${group}\tSUCCESS\t${VERIFY_MAPPED}\t${VERIFY_BYTES}\t${elapsed}"
        ((succeeded++))
        rm -rf "$sort_tmp" "$out_dir/_STARtmp" "$out_dir/_STARgenome" "$out_dir/_STARpass1" \
            "${prefix}_STARtmp" "${prefix}_STARgenome" "${prefix}_STARpass1"
        rm -f "$unsorted"
    else
        echo "  FAILED: check $log_dir/${sample}.* and ${prefix}Log.*" >&2
        log_status -e "${sample}\t${group}\tFAILED\t0\t0\t${elapsed}\tsee_alignment_logs"
        ((failed++))
        failed_samples+=("$sample")
        # Free space from partial output so the next sample can still run.
        rm -f "$unsorted" "$sorted" "${sorted}.bai" "${sorted%.bam}.bai"
        rm -rf "$sort_tmp" "$out_dir/_STARtmp" "$out_dir/_STARgenome" "$out_dir/_STARpass1" \
            "${prefix}_STARtmp" "${prefix}_STARgenome" "${prefix}_STARpass1"
    fi
done

printf '\nFinished: %d succeeded, %d skipped, %d failed (of %d samples).\n' \
    "$succeeded" "$skipped" "$failed" "$samples"
if (( failed > 0 )); then
    printf 'Failed samples: %s\n' "${failed_samples[*]}" >&2
fi
printf 'Status log: %s\n' "$status_log"
printf 'Free disk at end: %s GiB\n' "$(free_disk_gb)"

(( failed == 0 ))
