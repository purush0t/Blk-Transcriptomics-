#!/usr/bin/env bash
# Install everything needed for the RNA-seq pipeline.
# See README.md for the recommended Micromamba environment setup.
#
# Alternative: system packages + R/Bioconductor (Ubuntu/Debian, run as root).
set -euo pipefail

echo "Installing system tools (FastQC, fastp, samtools, pigz, R, Python)..."
apt-get update
DEBIAN_FRONTEND=noninteractive apt-get install -y \
    wget curl gzip pigz samtools fastqc fastp \
    r-base python3 python3-pip

echo "Installing R packages (DESeq2, clusterProfiler, annotation, plots)..."
Rscript - <<'RS'
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "enrichplot"),
                     ask = FALSE, update = FALSE)
install.packages(c("ggplot2", "ggrepel"), repos = "https://cloud.r-project.org")
RS

cat <<'EOF'

STAR is not packaged on all distributions. If `STAR --version` fails:
  Download a prebuilt binary from https://github.com/alexdobin/STAR/releases
  and place STAR in a directory on your PATH.

Verify the installation:
  STAR --version
  samtools --version | head -1
  fastqc --version
  fastp --version
  Rscript -e 'for (p in c("DESeq2","clusterProfiler","org.Hs.eg.db","enrichplot","ggplot2","ggrepel")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
EOF
