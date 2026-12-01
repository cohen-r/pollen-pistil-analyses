############################################################
# scripts/deg/01_deseq2.R
# Differential expression for one maternal species: each pollination
# treatment vs. the no-pollen control.
#
#   Rscript scripts/deg/01_deseq2.R pedicularis
#   Rscript scripts/deg/01_deseq2.R mimulus
#
# Writes to results/deg/<species>/:
#   dds.rds, res_list.rds, deg_list.rds, deg_tables/<label>_degs.csv,
#   all_results/<label>_all_genes.csv, qc_*.svg
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
})
prefer_dplyr()

## ---- 1. Counts and sample metadata -------------------------------------------
excluded <- read_sample_metadata(included_only = FALSE) %>% dplyr::filter(!include)
if (nrow(excluded) > 0) {
  message("Excluded samples (see data/rnaseq/sample_metadata.csv):")
  print(excluded %>% dplyr::select(sample_id, exclusion_reason))
}

metadata <- read_sample_metadata()
counts   <- read_count_matrix()

metadata$treatment <- relevel(factor(metadata$treatment), ref = "control")
rownames(metadata) <- metadata$sample_id
stopifnot(setequal(levels(metadata$treatment), c("control", crosses$code)))
print(table(metadata$treatment))

## ---- 2. DESeq2 ------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(round(as.matrix(counts)), colData = metadata, design = ~ treatment)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res_list <- setNames(
  lapply(crosses$code, function(code)
    results(dds, name = paste0("treatment_", code, "_vs_control"))),
  crosses$code
)

## ---- 3. Save results ------------------------------------------------------------
# deg_list keeps lowercase cross names (deg_list$pgxpg, ...) for downstream code
deg_list <- setNames(lapply(res_list, filter_degs), crosses$cross)

dir.create(file.path(RESULTS_DIR, "deg_tables"),  showWarnings = FALSE)
dir.create(file.path(RESULTS_DIR, "all_results"), showWarnings = FALSE)
walk2(deg_list, crosses$label, ~ write.csv(.x,
  file.path(RESULTS_DIR, "deg_tables", paste0(.y, "_degs.csv")), row.names = FALSE))
walk2(res_list, crosses$label, ~ write.csv(
  rownames_to_column(as.data.frame(.x), "gene"),
  file.path(RESULTS_DIR, "all_results", paste0(.y, "_all_genes.csv")), row.names = FALSE))

saveRDS(dds,      file.path(RESULTS_DIR, "dds.rds"))
saveRDS(res_list, file.path(RESULTS_DIR, "res_list.rds"))
saveRDS(deg_list, file.path(RESULTS_DIR, "deg_list.rds"))

deg_summary <- tibble(label = crosses$label,
                      up    = map_int(deg_list, ~ sum(.x$log2FoldChange > 0)),
                      down  = map_int(deg_list, ~ sum(.x$log2FoldChange < 0)),
                      total = map_int(deg_list, nrow))
print(deg_summary)
write.csv(deg_summary, file.path(RESULTS_DIR, "deg_counts_main_threshold.csv"), row.names = FALSE)

## ---- 4. QC figures ---------------------------------------------------------------
rld <- rlog(dds, blind = TRUE)

svg(file.path(RESULTS_DIR, "qc_dispersion.svg")); plotDispEsts(dds); dev.off()
save_svg(plotPCA(rld, intgroup = "treatment") + theme_minimal(), "qc_pca.svg")

svg(file.path(RESULTS_DIR, "qc_sample_correlation.svg"), width = 8, height = 8)
pheatmap(cor(assay(rld)), annotation_col = metadata[, "treatment", drop = FALSE])
dev.off()
