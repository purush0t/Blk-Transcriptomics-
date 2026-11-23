#!/usr/bin/env python3
"""Build a gene count matrix from STAR ReadsPerGene.out.tab files.

No third-party Python packages are required.

Example
-------
python3 make_count_matrix.py \
    -i "../healthy/*/fastp_output/aligned_results/*ReadsPerGene.out.tab" \
       "../diseased/*/fastp_output/aligned_results/*ReadsPerGene.out.tab" \
    -c 1 -o combined_counts.csv
"""

import argparse
import csv
import glob
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="Directories, glob patterns, or individual ReadsPerGene.out.tab files")
    p.add_argument("-o", "--output", default="combined_counts.csv",
                   help="Output CSV path (default: combined_counts.csv)")
    p.add_argument("-c", "--col", type=int, choices=(1, 2, 3), default=1,
                   help="Counts column: 1=unstranded, 2=forward strand, "
                        "3=reverse strand (default: 1)")
    return p.parse_args()


def resolve_files(items):
    found = set()
    for item in items:
        if os.path.isdir(item):
            found.update(glob.glob(os.path.join(item, "**", "*ReadsPerGene.out.tab"),
                                   recursive=True))
        elif any(ch in item for ch in "*?["):
            found.update(glob.glob(item, recursive=True))
        elif os.path.isfile(item):
            found.add(item)
    return sorted(found)


def sample_name(path):
    base = os.path.basename(path)
    name = base.split("_ReadsPerGene.out.tab")[0].rstrip("._")
    return name or os.path.basename(os.path.dirname(os.path.abspath(path)))


def main():
    args = parse_args()
    files = resolve_files(args.input)
    if not files:
        sys.exit("ERROR: no ReadsPerGene.out.tab files found for the given input(s).")

    counts = {}
    gene_order = None
    for path in files:
        sid = sample_name(path)
        if sid in counts:
            sys.exit("ERROR: duplicate sample name '%s' from %s" % (sid, path))
        values = {}
        with open(path, newline="") as fh:
            for line in fh:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 4:
                    continue
                if fields[0].startswith("N_"):
                    continue
                values[fields[0]] = int(fields[args.col])
        if gene_order is None:
            gene_order = list(values)
        elif list(values) != gene_order:
            sys.exit("ERROR: gene IDs/order differ in %s" % path)
        counts[sid] = values
        print("  %-20s %d genes" % (sid, len(values)))

    with open(args.output, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["gene_id"] + list(counts))
        for gene in gene_order:
            writer.writerow([gene] + [counts[s][gene] for s in counts])

    print("Wrote %s: %d genes x %d samples" %
          (args.output, len(gene_order), len(counts)))


if __name__ == "__main__":
    main()
