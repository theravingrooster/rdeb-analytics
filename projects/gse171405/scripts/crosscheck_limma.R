# Cross-check of src/limma_lite.py against R limma (lmFit -> eBayes).
# Run from projects/gse171405 after notebook 02 has written results/:
#   Rscript scripts/crosscheck_limma.R
# Needs R + Bioconductor limma (e.g. Debian/Ubuntu: apt install r-bioc-limma).
suppressMessages(library(limma))
expr <- read.csv(gzfile("results/expr_gene_level_filtered.csv.gz"), row.names = 1, check.names = FALSE)
meta <- read.csv("results/sample_table.csv", stringsAsFactors = FALSE)
meta <- meta[match(colnames(expr), meta$sample_id), ]
stopifnot(all(meta$sample_id == colnames(expr)))

run <- function(g1, g2, paired) {
  keep <- meta$group %in% c(g1, g2)
  m <- meta[keep, ]; y <- as.matrix(expr[, keep])
  grp <- factor(ifelse(m$group == g1, "g1", "g2"), levels = c("g2", "g1"))
  design <- if (paired) model.matrix(~ factor(m$donor) + grp) else model.matrix(~ grp)
  fit <- eBayes(lmFit(y, design))
  tt <- topTable(fit, coef = ncol(design), number = Inf, sort.by = "none", adjust.method = "BH")
  data.frame(gene = rownames(tt), log2FC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val,
             stringsAsFactors = FALSE)
}
comps <- list(EBw_vs_EBn_paired = c("EBw", "EBn", TRUE), EBn_vs_HC = c("EBn", "HC", FALSE), EBw_vs_HC = c("EBw", "HC", FALSE))
out <- list()
for (nm in names(comps)) {
  cc <- comps[[nm]]
  r <- run(cc[1], cc[2], as.logical(cc[3]))
  py <- read.csv(sprintf("results/de_%s.csv", nm))
  j <- merge(r, py, by = "gene", suffixes = c("_R", "_py"))
  sigR <- j$FDR_R < 0.05 & abs(j$log2FC_R) >= 1
  sigP <- j$FDR_py < 0.05 & abs(j$log2FC_py) >= 1
  out[[nm]] <- data.frame(
    comparison = nm, genes_compared = nrow(j),
    max_abs_diff_log2FC = max(abs(j$log2FC_R - j$log2FC_py)),
    max_abs_diff_t = max(abs(j$t_R - j$t_py)),
    max_rel_diff_P = max(abs(j$P_R - j$P_py) / j$P_R),
    max_abs_diff_FDR = max(abs(j$FDR_R - j$FDR_py)),
    cor_t = cor(j$t_R, j$t_py),
    n_sig_R = sum(sigR), n_sig_py = sum(sigP), n_sig_disagree = sum(sigR != sigP))
}
res <- do.call(rbind, out)
print(res, digits = 4)
write.csv(res, "results/limma_crosscheck_summary.csv", row.names = FALSE)
