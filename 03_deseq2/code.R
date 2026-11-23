# ============================================================
# Generic DESeq2 differential expression + GO/KEGG enrichment
#
# Works with any number of samples and any group names, provided
# exactly two groups are present in the sample sheet.
#
# Usage (run from this directory):
#   Rscript code.R [samples.tsv] [combined_counts.csv] [results_dir]
#
# Defaults: samples.tsv, combined_counts.csv, results
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
sheet_file  <- if (length(args) >= 1) args[1] else "samples.tsv"
counts_file <- if (length(args) >= 2) args[2] else "combined_counts.csv"
out_dir     <- if (length(args) >= 3) args[3] else "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
})

# ----------------------------
# Sample sheet and count matrix
# ----------------------------
sheet <- read.table(sheet_file, header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, check.names = FALSE)
needed <- c("sample_id", "group")
if (!all(needed %in% colnames(sheet)))
    stop("Sample sheet must contain columns: sample_id, group")

sheet <- sheet[!is.na(sheet$sample_id) & nzchar(sheet$sample_id), , drop = FALSE]
if (anyDuplicated(sheet$sample_id))
    stop("Duplicate sample_id values in the sample sheet")

groups <- unique(sheet$group)
if (length(groups) != 2)
    stop("Exactly two groups are required; found: ", paste(groups, collapse = ", "))

# The first group is the control/reference unless a 'role' column says otherwise.
if ("role" %in% colnames(sheet)) {
    control <- unique(sheet$group[sheet$role == "control"])
    test    <- unique(sheet$group[sheet$role == "test"])
    if (length(control) != 1 || length(test) != 1)
        stop("Column 'role' must contain exactly one 'control' and one 'test' group")
} else {
    control <- groups[1]
    test    <- groups[2]
}

counts <- read.table(counts_file, header = TRUE, sep = ",", row.names = 1,
                     check.names = FALSE)
missing_samples <- setdiff(sheet$sample_id, colnames(counts))
if (length(missing_samples))
    stop("Samples in sheet missing from count matrix: ",
         paste(missing_samples, collapse = ", "))
counts <- counts[, sheet$sample_id, drop = FALSE]

cat("Samples:", nrow(sheet), "(", sum(sheet$group == control), control, "/",
    sum(sheet$group == test), test, ")\n")
cat("Contrast:", test, "vs", control, "\n")
print(dim(counts))

# ----------------------------
# DESeq2
# ----------------------------
colData <- data.frame(
    row.names = sheet$sample_id,
    condition = factor(sheet$group, levels = c(control, test))
)
print(colData)

dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData   = colData,
                              design    = ~ condition)
dds <- dds[rowSums(counts(dds)) > 1, ]
cat("Genes after pre-filtering:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", test, control))
res <- res[order(res$padj), ]

degs <- subset(res, abs(log2FoldChange) >= 2 & padj <= 0.05)
cat("Significant DEGs:", nrow(degs), "\n")
cat("  Up in", test, ":", sum(degs$log2FoldChange > 0), "\n")
cat("  Down in", test, ":", sum(degs$log2FoldChange < 0), "\n")

all_csv  <- file.path(out_dir, sprintf("DESeq2_all_%s_vs_%s.csv",  test, control))
filt_csv <- file.path(out_dir, sprintf("DESeq2_filtered_%s_vs_%s.csv", test, control))
all_tsv  <- file.path(out_dir, sprintf("DESeq2_all_%s_vs_%s.tsv",  test, control))
filt_tsv <- file.path(out_dir, sprintf("DESeq2_filtered_%s_vs_%s.tsv", test, control))

write.csv(as.data.frame(res),  file = all_csv)
write.csv(as.data.frame(degs), file = filt_csv)
write.table(as.data.frame(res),  file = all_tsv,  sep = "\t",
            row.names = TRUE, quote = FALSE, col.names = NA)
write.table(as.data.frame(degs), file = filt_tsv, sep = "\t",
            row.names = TRUE, quote = FALSE, col.names = NA)

# ----------------------------
# PCA
# ----------------------------
vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pca_var <- round(100 * attr(pca, "percentVar"))

p_pca <- ggplot(pca, aes(PC1, PC2, color = condition)) +
    geom_point(size = 4) +
    xlab(paste0("PC1: ", pca_var[1], "% variance")) +
    ylab(paste0("PC2: ", pca_var[2], "% variance")) +
    ggtitle("PCA (VST-normalised counts)") +
    theme_bw(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, sprintf("PCA_%s_vs_%s.png", control, test)),
       p_pca, width = 7, height = 5, dpi = 300)
ggsave(file.path(out_dir, sprintf("PCA_%s_vs_%s.tiff", control, test)),
       p_pca, width = 7, height = 5, dpi = 300, device = "tiff", compression = "none")

# ----------------------------
# Volcano plot
# ----------------------------
volc <- as.data.frame(res)
volc$gene <- rownames(volc)
volc$status <- "NS"
volc$status[volc$log2FoldChange >= 2 & volc$padj <= 0.05]  <- "Up"
volc$status[volc$log2FoldChange <= -2 & volc$padj <= 0.05] <- "Down"
volc$status <- factor(volc$status, levels = c("Up", "Down", "NS"))

p_volc <- ggplot(volc, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
    geom_point(size = 1, alpha = 0.7) +
    scale_color_manual(values = c(Up = "#d73027", Down = "#4575b4", NS = "grey70")) +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    labs(title = paste(test, "vs", control),
         x = "log2 fold change", y = "-log10 adjusted p-value") +
    theme_bw(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, sprintf("Volcano_%s_vs_%s.png", test, control)),
       p_volc, width = 7, height = 5, dpi = 300)

# ----------------------------
# GO / KEGG enrichment
# ----------------------------
up_genes   <- subset(degs, log2FoldChange >= 2)
down_genes <- subset(degs, log2FoldChange <= -2)
up_symbols   <- rownames(up_genes)
down_symbols <- rownames(down_genes)
bg_symbols   <- rownames(res)

cat("Up gene IDs:", length(up_symbols), " Down gene IDs:", length(down_symbols), "\n")

up_df <- bitr(up_symbols, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
down_df <- bitr(down_symbols, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_df <- bitr(bg_symbols, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego_up <- enrichGO(gene = up_df$ENTREZID, universe = bg_df$ENTREZID,
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05)
ego_down <- enrichGO(gene = down_df$ENTREZID, universe = bg_df$ENTREZID,
                     OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                     pAdjustMethod = "BH", pvalueCutoff = 0.05)
ekegg_up <- enrichKEGG(gene = up_df$ENTREZID, universe = bg_df$ENTREZID,
                       organism = "hsa", pvalueCutoff = 0.05, pAdjustMethod = "BH")
ekegg_down <- enrichKEGG(gene = down_df$ENTREZID, universe = bg_df$ENTREZID,
                         organism = "hsa", pvalueCutoff = 0.05, pAdjustMethod = "BH")

capitalize_terms <- function(x) {
    sapply(x, function(s) {
        s <- tolower(s)
        s <- gsub("(^|[[:space:]])([a-z])", "\\1\\U\\2", s, perl = TRUE)
        return(s)
    })
}
for (obj in c("ego_up", "ego_down", "ekegg_up", "ekegg_down")) {
    o <- get(obj)
    if (!is.null(o) && nrow(as.data.frame(o)) > 0)
        o@result$Description <- capitalize_terms(o@result$Description)
    assign(obj, o)
}

bar_theme <- theme(
    axis.text.y  = element_text(size = 12, face = "bold"),
    axis.title   = element_text(size = 14, face = "bold"),
    plot.title   = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold")
)

save_barplot <- function(obj, title, prefix, colours) {
    if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
        cat("No enriched terms for:", title, "- plot skipped\n")
        return(invisible(NULL))
    }
    options(enrichplot.colours = colours)
    p <- barplot(obj, showCategory = 20, title = title, x = "GeneRatio") + bar_theme
    ggsave(file.path(out_dir, paste0(prefix, ".png")), p, width = 9, height = 7, dpi = 300)
    ggsave(file.path(out_dir, paste0(prefix, ".tiff")), p,
           width = 9, height = 7, dpi = 300, device = "tiff", compression = "none")
}

save_barplot(ego_up,     sprintf("GO BP Up (%s)", test),     "GO_BP_UP",   c("#59a89c", "#f0c571"))
save_barplot(ego_down,   sprintf("GO BP Down (%s)", test),   "GO_BP_DOWN", c("#f0c571", "#fbe9c4"))
save_barplot(ekegg_up,   sprintf("KEGG Up (%s)", test),      "KEGG_UP",    c("#75E0B0", "#006072"))
save_barplot(ekegg_down, sprintf("KEGG Down (%s)", test),    "KEGG_DOWN",  c("#75E0B0", "#006072"))

write.table(as.data.frame(ego_up),   file.path(out_dir, "GO_UP_ORA.tsv"),   sep = "\t", row.names = FALSE, quote = FALSE)
write.table(as.data.frame(ego_down), file.path(out_dir, "GO_DOWN_ORA.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(as.data.frame(ekegg_up), file.path(out_dir, "KEGG_UP_ORA.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(as.data.frame(ekegg_down), file.path(out_dir, "KEGG_DOWN_ORA.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Analysis complete. Outputs written to:", out_dir, "\n")
