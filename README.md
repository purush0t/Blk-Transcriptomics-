# Generic RNA-seq pipeline: FastQC → fastp → STAR → DESeq2 / GO / KEGG

This repository contains a reusable pipeline for paired-end RNA-seq experiments.
It works with **any number of samples in any number of grouping folders**: the
scripts discover `*_read1.fastq.gz` / `*_read2.fastq.gz` pairs recursively, and
the DESeq2 step is driven by a small sample sheet that defines the two groups
to compare. The current project (3 healthy vs 3 diseased DLPFC samples) is a
worked example at the end.

---

## 1. Requirements and setup

### 1.1 Software

With Micromamba on your `PATH`, run these commands from the project directory.
The root prefix stores the environment and package cache in `.micromamba/`.
[Micromamba installation guide](https://mamba.readthedocs.io/en/stable/installation/micromamba-installation.html)

```bash
export MAMBA_ROOT_PREFIX="$PWD/.micromamba"
micromamba create --yes --strict-channel-priority --file environment.yml
eval "$(micromamba shell hook --shell bash)"
micromamba activate rna-seq-pipeline
```

This installs Python, STAR, samtools, FastQC, fastp, pigz, R 4.3+, DESeq2,
clusterProfiler, org.Hs.eg.db, enrichplot, ggplot2 and ggrepel.

**Alternative (Ubuntu/Debian system packages + R):**

```bash
sudo bash install_dependencies.sh
```

If `STAR --version` fails with the system package setup, download a prebuilt
release and put it on your `PATH`. [STAR releases](https://github.com/alexdobin/STAR/releases)

Verify:

```bash
STAR --version
samtools --version | head -1
fastqc --version
fastp --version
python3 --version
Rscript -e 'for (p in c("DESeq2","clusterProfiler","org.Hs.eg.db","enrichplot","ggplot2","ggrepel")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

The count-matrix script uses only the Python standard library, so no Python
packages need to be installed for that step.

### 1.2 Reference genome

A STAR genome directory is required. The one used here was built with:

```bash
STAR --runThreadN 12 --runMode genomeGenerate \
     --genomeDir genomeDir \
     --genomeFastaFiles softmasked.fa \
     --sjdbGTFfile genes.gtf \
     --sjdbOverhang 150
```

- `softmasked.fa`: reference genome FASTA (soft-masked).
- `genes.gtf`: gene annotation whose gene IDs are Ensembl IDs (`ENSG...`) — the
  DESeq2 enrichment step converts Ensembl → Entrez via `org.Hs.eg.db`.
- `--sjdbOverhang` should be `read_length - 1` (150 here for 151 bp reads).
- The resulting index is ~31 GB for human; STAR loads it into RAM (>35 GB
  recommended, ~56 GB free was available in this run).

### 1.3 Resources

| Step | Threads | RAM | Disk |
|---|---|---|---|
| FastQC / fastp | 9–11 | low | ~20 GB FASTQ per sample |
| STAR + sort | 8 + 4 default | STAR ~35 GB for human genome; sort up to `threads × -m` (4 GB at defaults) | sorted BAM ~10–15 GB/sample; sort temp up to `threads × -m` on disk |
| DESeq2 / ORA | 1–2 | a few GB | small |

The alignment script streams STAR's unsorted BAM directly into `samtools sort`,
so the large intermediate BAM is never written to disk. Sort temp files go to
disk (`/tmp` here is a 30 GB tmpfs, so `-T` points to the sample's output dir).
**STAR and sort run at the same time**, so their memory adds up. The script now
defaults to `STAR_THREADS=8 SORT_THREADS=4 SORT_RAM=1G MIN_FREE_GB=20`, which
keeps the peak near 40 GB, and performs a memory preflight check that aborts
with a clear message if the estimated peak exceeds `MemAvailable`. Override the
defaults if your machine has more RAM:

```bash
STAR_THREADS=12 SORT_THREADS=8 SORT_RAM=2G \
  bash run_star_alignment_lowmem.sh . /path/to/genomeDir
```

The low-memory defaults finished a 158 M-pair sample in ~33 min on the 59 GiB
test machine.

---

## 2. Input layout

Put FASTQ pairs anywhere below the project directory. Folder names are
irrelevant — `healthy/`, `diseased/`, `control/`, `treated/`, etc. are all fine:

```
project/
├── healthy/SRR1/fastq/SRR1_read1.fastq.gz
├── healthy/SRR1/fastq/SRR1_read2.fastq.gz
├── diseased/SRR2/..._read1.fastq.gz
└── diseased/SRR2/..._read2.fastq.gz
```

Requirements:

- File names must end in `_read1.fastq.gz` and `_read2.fastq.gz` with matching
  prefixes.
- Files must be non-empty and gzip-valid (see Troubleshooting).

---

## 3. Quick start

From the project directory with `rna-seq-pipeline` active:

```bash
./run_pipeline.sh . /path/to/genomeDir all
```

To run from a fresh shell or a job script, use `micromamba run` from the project
directory. [Micromamba user guide](https://mamba.readthedocs.io/en/stable/user_guide/micromamba.html)

```bash
micromamba --root-prefix "$PWD/.micromamba" run -n rna-seq-pipeline \
  bash run_pipeline.sh . /path/to/genomeDir all
```

The same `micromamba run` prefix works with `bash run_qc.sh`,
`bash run_star_alignment.sh`, and `bash run_star_alignment_lowmem.sh`.

Or run one step at a time (recommended the first time):

```bash
# 1. FastQC + fastp
bash run_qc.sh both .

# 2. STAR alignment (sequential, low-RAM)
bash run_star_alignment_lowmem.sh . /path/to/genomeDir

# 3. Gene count matrix from STAR ReadsPerGene.out.tab
python3 03_deseq2/make_count_matrix.py -i . -c 1 -o 03_deseq2/combined_counts.csv

# 4. Edit the sample sheet, then run DESeq2 + GO/KEGG
nano 03_deseq2/samples.tsv
cd 03_deseq2
Rscript code.R
Rscript exploratory_nominal_p0.05_lfc2/code.R
```

Useful environment variables:

| Variable | Script | Default | Meaning |
|---|---|---|---|
| `DRY_RUN=1` | `run_qc.sh`, `run_star_alignment_lowmem.sh` | off | print commands only |
| `STAR_THREADS` | alignment | 12 | STAR threads |
| `SORT_THREADS` | alignment | 12 | samtools sort/index threads |
| `SORT_RAM` | alignment | 2G | max RAM per sort thread |
| `SORT_MODE` | alignment | stream | `stream` or `file` (write unsorted BAM first) |
| `MIN_FREE_GB` | alignment | 60 | stop if free disk drops below this |
| `COUNT_COLUMN` | `run_pipeline.sh` | 1 | 1=unstranded, 2=forward, 3=reverse |
| `SUMMARY_LOG` | alignment | `alignment_status.log` | alignment status log path |

Existing completed outputs are skipped: the QC script checks for its reports,
and the alignment script checks for a valid sorted BAM, index, `Log.final.out`,
`ReadsPerGene.out.tab` and `SJ.out.tab`.

---

## 4. Sample sheet (`03_deseq2/samples.tsv`)

Tab-separated, one row per sample:

| sample_id | group | role |
|---|---|---|
| SRR31437335 | healthy | control |
| SRR31437336 | healthy | control |
| SRR31437337 | healthy | control |
| SRR31437328 | diseased | test |
| SRR31437329 | diseased | test |
| SRR31437330 | diseased | test |

- `sample_id` must exactly match a column name in `combined_counts.csv`.
- Exactly **two** distinct `group` values are required; they can be named
  anything (`control`/`treatment`, `healthy`/`diseased`, etc.).
- `role` is optional. If present, the `control` group is the reference and the
  `test` group is the comparison; if absent, the first group in the file is the
  control.
- Any number of samples per group is allowed (including unbalanced designs).

Output names are generated from these labels, e.g. for `test=diseased`,
`control=healthy`: `DESeq2_all_diseased_vs_healthy.csv`,
`PCA_healthy_vs_diseased.png`, `Volcano_diseased_vs_healthy.png`.

If `samples.tsv` does not exist, `run_pipeline.sh ... deseq` creates a template
from the count matrix header; edit the `group`/`role` columns before rerunning.

---

## 5. Outputs

| Path | Contents |
|---|---|
| `<sample>/fqc_results/` | FastQC HTML/ZIP reports |
| `<sample>/fastp_output/` | Trimmed FASTQs, fastp HTML/JSON, `aligned_results/` |
| `<sample>/fastp_output/aligned_results/` | Sorted BAM + `.bai`, STAR logs, `ReadsPerGene.out.tab`, `SJ.out.tab` |
| `alignment_status.log`, `alignment_logs/` | Per-sample SUCCESS/FAILED status and tool stderr |
| `03_deseq2/combined_counts.csv` | Gene × sample count matrix |
| `03_deseq2/results/` | DEG tables, PCA/volcano, GO/KEGG ORA tables and barplots, `run.log`, `sessionInfo.txt` |
| `03_deseq2/exploratory_nominal_p0.05_lfc2/` | Nominal-p gene lists, ORA tables, plots, logs |

DESeq2 settings: design `~ condition`, pre-filter `rowSums(counts) > 1`,
contrast `test vs control`, DEGs at `padj <= 0.05` and `|log2FC| >= 2`.
GO-BP and KEGG ORA use all tested genes as background and BH adjustment.
Enrichment barplots wrap long term names onto multiple lines and automatically
resize the canvas to the number of terms plotted, so the y-axis labels do not
overlap. Change `max_terms` (default 20) or `wrap_width` (default 60) in the
`save_barplot()` calls in `code.R` to alter this.
The volcano plot labels the significant DEGs with gene symbols using
`ggrepel`, which prevents label collisions. `label_top_n` in `code.R` controls
how many are labelled (default: all 51 significant genes; set it lower for a
cleaner plot, since all ~44,000 dots cannot be labelled readably).

---

## 6. Validation

```bash
# Every BAM should pass and have an index
for b in */*/fastp_output/aligned_results/*Aligned.sortedByCoord.out.bam; do
    samtools quickcheck -v "$b" && echo "OK: $b"
done

# Alignment summary
cat alignment_status.log

# DESeq2 log
grep -E 'Samples:|Contrast:|Genes after|Significant DEGs' 03_deseq2/results/run.log
```

---

## 7. Troubleshooting

| Problem | Fix |
|---|---|
| `gzip: unexpected end of file` / FASTQ quality-length error | The FASTQ is truncated. Re-download it, or trim both mates to the last complete synchronized record (see `repair_SRR31437337_fastq.sh` in this project). |
| STAR run filled the disk with `_STARtmp/BAMsort` files | Use `run_star_alignment_lowmem.sh` (unsorted BAM streamed to `samtools sort`, `-m 2G`, `-T` on disk, not tmpfs). Delete leftover `_STARtmp`/`_STARpass1` directories from the failed run. |
| `samtools sort: Cannot allocate memory` | Reduce `SORT_RAM` (e.g. `1G`) or `SORT_THREADS`; total sort RAM ≈ threads × SORT_RAM. |
| STAR shows `Killed` and sort says `truncated file` | The OOM killer stopped STAR mid-stream. Peak RAM = STAR (~35 GB) + sort threads × `SORT_RAM`. Use `STAR_THREADS=8 SORT_THREADS=4 SORT_RAM=1G`; the failed status log is backed up in `alignment_logs/`. |
| No reads / wrong strand counts | Choose the correct `COUNT_COLUMN` (1 unstranded, 2 forward, 3 reverse; Illumina TruSeq-style libraries are often reverse, column 3). |
| `bitr` fails to map gene IDs | The GTF gene IDs must be Ensembl `ENSG...` IDs matching the `org.Hs.eg.*` package for the organism. |
| KEGG enrichment fails | `enrichKEGG` downloads annotation from `rest.kegg.jp`; internet access is required. |
| Alignment says `SKIPPED` | The outputs for that sample already exist and passed validation. Delete that sample's `aligned_results/` folder to force a fresh run. |

---

## 8. Worked example — this project

Six human DLPFC samples; healthy = control, diseased = test.

- Counts: 78,941 Ensembl genes × 6 samples (STAR unstranded column).
- DESeq2: 44,413 genes after pre-filtering; **51 strict DEGs**
  (44 up in diseased, 7 down).
- GO-BP: 37 down-regulated terms (MHC class I antigen processing); no
  significant up-regulated terms. KEGG: 1 up-regulated term.
- Exploratory (nominal `p < 0.05`): 272 up / 126 down genes; 27 GO-up, 12
  GO-down, 13 KEGG-up terms.

**Caveat:** all healthy samples are female (high `XIST`, no Y-gene expression)
and all diseased samples are male (high `RPS4Y1`, `USP9Y`, `NLGN4Y`, no `XIST`).
Sex is confounded with disease, so the strongest DEGs and enrichment terms are
sex-driven. A sex-matched or sex-adjusted design is required for a
disease-specific interpretation. SRR31437337 was aligned from repaired FASTQs
(5,509 of 158.6 M read pairs, 0.003%, were dropped); originals are preserved as
`*.fastq.gz.truncated`.
