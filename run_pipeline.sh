#!/usr/bin/env bash
# Orchestrate the RNA-seq pipeline for any number of paired-end samples.
#
# Usage: ./run_pipeline.sh [project_directory] [genome_directory] [steps]
#
#   project_directory  default: . (current directory)
#   genome_directory   default: /home/hbp/Documents/rna_seq/alignment/genomeDir
#   steps              default: all
#                      comma-separated subset of: qc,align,count,deseq
#
# Examples:
#   ./run_pipeline.sh . /path/to/genomeDir all
#   ./run_pipeline.sh . /path/to/genomeDir count,deseq
#
# Input layout: FASTQ pairs named *_read1.fastq.gz / *_read2.fastq.gz anywhere
# below the project directory (they may be in healthy/, diseased/, or any
# other sample folders). The scripts discover them automatically.

set -uo pipefail

project_dir=${1:-.}
genome_dir=${2:-/home/hbp/Documents/rna_seq/alignment/genomeDir}
steps=${3:-all}

if [[ ! -d $project_dir ]]; then
    echo "Error: project directory not found: $project_dir" >&2; exit 2
fi
project_dir=$(cd "$project_dir" && pwd)
deseq_dir=$project_dir/03_deseq2

if [[ $steps == all ]]; then
    steps=qc,align,count,deseq
fi
IFS=',' read -r -a requested <<< "$steps"

run_step() {
    local step=$1
    case $step in
        qc)
            echo "=== FastQC / fastp ==="
            bash "$project_dir/run_qc.sh" both "$project_dir"
            ;;
        align)
            echo "=== STAR alignment ==="
            bash "$project_dir/run_star_alignment_lowmem.sh" "$project_dir" "$genome_dir"
            ;;
        count)
            echo "=== Count matrix ==="
            mkdir -p "$deseq_dir"
            python3 "$deseq_dir/make_count_matrix.py" \
                -i "$project_dir" -c "${COUNT_COLUMN:-1}" \
                -o "$deseq_dir/combined_counts.csv"
            ;;
        deseq)
            echo "=== DESeq2 / GO / KEGG ==="
            local sheet=$deseq_dir/samples.tsv
            if [[ ! -f $sheet ]]; then
                python3 - "$deseq_dir/combined_counts.csv" "$sheet" <<'PY'
import csv, sys
counts, sheet = sys.argv[1], sys.argv[2]
with open(counts) as fh:
    samples = next(csv.reader(fh))[1:]
with open(sheet, 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['sample_id', 'group', 'role'])
    for s in samples:
        w.writerow([s, 'GROUP1', 'control'])
PY
                echo "Created template $sheet - edit group/role columns, then rerun this step." >&2
                exit 2
            fi
            (cd "$deseq_dir" &&
                Rscript code.R &&
                Rscript exploratory_nominal_p0.05_lfc2/code.R)
            ;;
        *)
            echo "Error: unknown step '$step' (choose qc,align,count,deseq,all)" >&2
            exit 2
            ;;
    esac
}

for step in "${requested[@]}"; do
    run_step "$step" || exit $?
done

echo "Pipeline finished: $steps"
