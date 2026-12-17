# Set CRAN mirror so install.packages works non-interactively
options(repos = c(CRAN = "https://cloud.r-project.org"))
# Differential expression between the two GSE76540 sample groups, using limma.
# Data: GSE76540, labelled MCF-7 (parental) vs MCF-7/ADR (doxorubicin-resistant)
# Platform: GPL570 (Affymetrix Human Genome U133 Plus 2.0 Array)
#
# READ THIS ALONGSIDE scripts/03_lineage_check.py.
#
# Taken at face value, the gene list below reads as a doxorubicin-resistance
# signature. The lineage check finds that the "MCF-7/ADR" samples are
# consistent with the ovarian OVCAR-8 lineage rather than with MCF-7, so much
# of what follows is the difference between two cell lineages, with a real
# ABCB1-driven resistance phenotype on top of it. The top hits include luminal
# breast identity genes (ESR1, FOXA1, GATA3, TFF1, KRT19, CDH1), which is the
# tell. This script is kept because that contrast is the point, not because the
# gene list should be read as a resistance mechanism.

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("limma", "hgu133plus2.db"), update = FALSE, ask = FALSE)

library(limma)
library(hgu133plus2.db)

# --- Load data ---
expr <- read.csv("data/processed/GSE76540_expression_matrix.csv", row.names = 1)
cat("Loaded expression matrix:", nrow(expr), "probes x", ncol(expr), "samples\n")

# --- Log2 transform (confirmed raw linear intensities in previous check) ---
# Add small offset to avoid log(0) issues, though min value was ~0.08 so not zero
expr_log2 <- log2(expr + 1)

# --- Define sample groups based on column order from metadata ---
# GSM2027638-40 = MCF-7 (parental), GSM2027641-43 = MCF-7/ADR (resistant)
group <- factor(c("Parental", "Parental", "Parental",
                   "Resistant", "Resistant", "Resistant"),
                 levels = c("Parental", "Resistant"))

cat("\nGroup assignment:\n")
print(data.frame(sample = colnames(expr_log2), group = group))

# --- Build design matrix and fit limma model ---
design <- model.matrix(~ group)
fit <- lmFit(expr_log2, design)
fit <- eBayes(fit)

# --- Extract results: Resistant vs Parental ---
results <- topTable(fit, coef = "groupResistant", number = Inf, sort.by = "P")

# --- Annotate probe IDs with gene symbols ---
probe_ids <- rownames(results)
gene_symbols <- mapIds(hgu133plus2.db, keys = probe_ids,
                        column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
results$gene_symbol <- gene_symbols[probe_ids]

# --- Save full results ---
write.csv(results, "data/processed/GSE76540_limma_DE_results.csv", row.names = TRUE)
cat("\nSaved full DE results to data/processed/GSE76540_limma_DE_results.csv\n")

# --- Quick summary ---
sig_results <- results[!is.na(results$adj.P.Val) & results$adj.P.Val < 0.05, ]
cat("\nTotal probes tested:", nrow(results), "\n")
cat("Significant DEGs (adj.P.Val < 0.05):", nrow(sig_results), "\n")
cat("Up in Resistant:", sum(sig_results$logFC > 0), "\n")
cat("Down in Resistant:", sum(sig_results$logFC < 0), "\n")

cat("\n--- Top 15 DEGs ---\n")
print(head(results[, c("gene_symbol", "logFC", "P.Value", "adj.P.Val")], 15))

# --- Check against published genes from literature (sanity check) ---
known_genes <- c("MT1E", "GSTP1", "LDHB", "TFF1", "FABP5")
cat("\n--- Checking known genes from literature ---\n")
known_check <- results[results$gene_symbol %in% known_genes, c("gene_symbol", "logFC", "adj.P.Val")]
print(known_check)