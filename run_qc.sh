#!/usr/bin/env bash
# Run FastQC and/or FastP for paired-end FASTQ files below a project directory.
# Usage: ./run_qc.sh [fastqc|fastp|both] [project_directory]
# Example: ./run_qc.sh both .

set -uo pipefail

usage() {
    cat <<'EOF'
Usage: run_qc.sh [fastqc|fastp|both] [project_directory]

The script searches recursively for paired FASTQ files.  Output is written next
to each sample's reads:
  fqc_results/   FastQC HTML and ZIP reports
  fastp_output/  trimmed reads plus FastP HTML and JSON reports

Existing complete results are skipped. Set DRY_RUN=1 to print commands only.
EOF
}

tool=${1:-}
project_dir=${2:-.}

if [[ -z $tool ]]; then
    read -r -p 'Tool to run (fastqc, fastp, or both): ' tool
fi
tool=${tool,,}
case $tool in
    fastqc|fastp|both) ;;
    -h|--help|help) usage; exit 0 ;;
    *) echo "Error: choose fastqc, fastp, or both." >&2; usage >&2; exit 2 ;;
esac

if [[ ! -d $project_dir ]]; then
    echo "Error: project directory not found: $project_dir" >&2
    exit 2
fi
project_dir=$(cd "$project_dir" && pwd)

if [[ ${DRY_RUN:-0} != 1 ]]; then
    for program in $([[ $tool == fastqc || $tool == both ]] && echo fastqc) $([[ $tool == fastp || $tool == both ]] && echo fastp); do
        command -v "$program" >/dev/null 2>&1 || {
            echo "Error: '$program' is not available on PATH." >&2
            exit 127
        }
    done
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

fastqc_done() {
    local r1=$1 r2=$2 out_dir=$3 b1 b2
    b1=$(basename "$r1"); b1=${b1%.fastq.gz}; b1=${b1%.fastq}; b1=${b1%.fq.gz}; b1=${b1%.fq}
    b2=$(basename "$r2"); b2=${b2%.fastq.gz}; b2=${b2%.fastq}; b2=${b2%.fq.gz}; b2=${b2%.fq}
    [[ -f "$out_dir/${b1}_fastqc.html" && -f "$out_dir/${b1}_fastqc.zip" &&
       -f "$out_dir/${b2}_fastqc.html" && -f "$out_dir/${b2}_fastqc.zip" ]]
}

process_pair() {
    local r1=$1 r2=$2 sample_dir sample_id fqc_dir fastp_dir
    sample_dir=$(dirname "$r1")
    sample_id=$(basename "$sample_dir")
    fqc_dir="$sample_dir/fqc_results"
    fastp_dir="$sample_dir/fastp_output"

    echo "Sample: ${r1#"$project_dir"/}"

    if [[ $tool == fastqc || $tool == both ]]; then
        if fastqc_done "$r1" "$r2" "$fqc_dir"; then
            echo '  FastQC: skipped (complete results found)'
        else
            [[ ${DRY_RUN:-0} == 1 ]] || mkdir -p "$fqc_dir"
            echo '  FastQC: running'
            run fastqc -t 9 -o "$fqc_dir" "$r1" "$r2"
        fi
    fi

    if [[ $tool == fastp || $tool == both ]]; then
        if [[ -s "$fastp_dir/${sample_id}_read1.fastq.gz" && -s "$fastp_dir/${sample_id}_read2.fastq.gz" &&
              -f "$fastp_dir/${sample_id}_fastp.html" && -f "$fastp_dir/${sample_id}_fastp.json" ]]; then
            echo '  FastP: skipped (complete results found)'
        else
            [[ ${DRY_RUN:-0} == 1 ]] || mkdir -p "$fastp_dir"
            echo '  FastP: running'
            run fastp -i "$r1" -I "$r2" \
                -o "$fastp_dir/${sample_id}_read1.fastq.gz" \
                -O "$fastp_dir/${sample_id}_read2.fastq.gz" \
                --detect_adapter_for_pe -w 11 \
                -h "$fastp_dir/${sample_id}_fastp.html" \
                -j "$fastp_dir/${sample_id}_fastp.json"
        fi
    fi
}

declare -a r1_files=() r2_files=()
# Detect conventional paired-end names: _1/_2, _R1/_R2, or .1/.2 before FASTQ extension.
while IFS= read -r -d '' r1; do
    name=$(basename "$r1")
    case $name in
        *_1.fastq.gz) r2="${r1%_1.fastq.gz}_2.fastq.gz" ;;
        *_1.fastq)    r2="${r1%_1.fastq}_2.fastq" ;;
        *_1.fq.gz)    r2="${r1%_1.fq.gz}_2.fq.gz" ;;
        *_1.fq)       r2="${r1%_1.fq}_2.fq" ;;
        *_R1.fastq.gz) r2="${r1%_R1.fastq.gz}_R2.fastq.gz" ;;
        *_R1.fastq)    r2="${r1%_R1.fastq}_R2.fastq" ;;
        *_R1.fq.gz)    r2="${r1%_R1.fq.gz}_R2.fq.gz" ;;
        *_R1.fq)       r2="${r1%_R1.fq}_R2.fq" ;;
        *.1.fastq.gz) r2="${r1%.1.fastq.gz}.2.fastq.gz" ;;
        *.1.fastq)    r2="${r1%.1.fastq}.2.fastq" ;;
        *.1.fq.gz)    r2="${r1%.1.fq.gz}.2.fq.gz" ;;
        *.1.fq)       r2="${r1%.1.fq}.2.fq" ;;
        *) continue ;;
    esac
    if [[ -f $r2 ]]; then
        r1_files+=("$r1")
        r2_files+=("$r2")
    else
        echo "Warning: R2 mate not found for $r1" >&2
    fi
done < <(find "$project_dir" -type f \( -name '*_1.fastq.gz' -o -name '*_1.fastq' -o -name '*_1.fq.gz' -o -name '*_1.fq' -o -name '*_R1.fastq.gz' -o -name '*_R1.fastq' -o -name '*_R1.fq.gz' -o -name '*_R1.fq' -o -name '*.1.fastq.gz' -o -name '*.1.fastq' -o -name '*.1.fq.gz' -o -name '*.1.fq' \) -print0 | sort -z)

samples=${#r1_files[@]}
if (( samples == 0 )); then
    echo 'No paired FASTQ files found.' >&2
    exit 1
fi
for ((i = 0; i < samples; i++)); do
    printf '\nSample %d of %d: %s\n' "$((i + 1))" "$samples" "${r1_files[i]#"$project_dir"/}"
    progress_bar "$i" "$samples"
    process_pair "${r1_files[i]}" "${r2_files[i]}"
    progress_bar "$((i + 1))" "$samples"
done
echo "Finished checking $samples paired-end sample(s)."
