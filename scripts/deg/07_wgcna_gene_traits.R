############################################################
# scripts/deg/07_wgcna_gene_traits.R
# Co-expression modules (WGCNA, on TPM) and the gene-trait table used
# by the hierarchical model (08_hmsc.R): module, coding length, GC
# content, mean expression, and number of GO terms.
#
#   Rscript scripts/deg/07_wgcna_gene_traits.R pedicularis
#
# Inputs: count matrix and CDS FASTA for the species (see 00_config.R),
#         results/annotation/<species>_vs_athal_blastp.tsv (optional: GO counts
#         and module GO enrichment are skipped without it)
# Writes to results/deg/<species>/wgcna/
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(Biostrings)
  library(WGCNA)
})
prefer_dplyr()
invisible(tryCatch(allowWGCNAThreads(), error = function(e) NULL))   # fails on single-core machines

WG_DIR <- file.path(RESULTS_DIR, "wgcna")
dir.create(WG_DIR, showWarnings = FALSE)

MIN_TOTAL_TPM <- 5      # keep genes with summed TPM >= 5 across samples
SOFT_POWER    <- 5      # chosen from the scale-free topology plot (soft_threshold.svg)

## ---- 1. Coding length and GC content (longest CDS per gene) --------------------------
cds <- readDNAStringSet(SP$cds)
cds_info <- tibble(gene   = SP$to_gene_id(names(cds)),
                   length = width(cds),
                   gc     = as.numeric(letterFrequency(cds, "GC", as.prob = TRUE))) %>%
  group_by(gene) %>%
  slice_max(length, n = 1, with_ties = FALSE) %>%
  ungroup()

## ---- 2. TPM ------------------------------------------------------------------------------
counts <- read_count_matrix()
has_len <- rownames(counts) %in% cds_info$gene
message(sum(!has_len), " of ", nrow(counts), " genes have no CDS sequence and are dropped")
counts <- counts[has_len, ]
len_kb <- cds_info$length[match(rownames(counts), cds_info$gene)] / 1000

rpk <- counts / len_kb
tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
tpm <- tpm[rowSums(tpm) >= MIN_TOTAL_TPM, ]
message(nrow(tpm), " genes with summed TPM >= ", MIN_TOTAL_TPM)
write.csv(tpm, file.path(WG_DIR, "tpm_filtered.csv"))

## ---- 3. Soft-thresholding power ------------------------------------------------------
input_mat <- t(tpm)   # samples x genes
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(input_mat, powerVector = powers, verbose = 0)

svg(file.path(WG_DIR, "soft_threshold.svg"), width = 9, height = 4.5)
par(mfrow = c(1, 2))
fit_r2 <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
plot(sft$fitIndices[, 1], fit_r2, type = "n", xlab = "Soft threshold (power)",
     ylab = "Scale-free topology fit, signed R^2", main = "Scale independence")
text(sft$fitIndices[, 1], fit_r2, labels = powers, col = "red")
abline(h = 0.9, col = "red")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5], type = "n", xlab = "Soft threshold (power)",
     ylab = "Mean connectivity", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")
dev.off()

## ---- 4. Modules -------------------------------------------------------------------------
cor_backup <- cor
cor <- WGCNA::cor   # blockwiseModules needs WGCNA's cor()
netwk <- blockwiseModules(input_mat, power = SOFT_POWER, networkType = "signed",
                          deepSplit = 2, pamRespectsDendro = FALSE, minModuleSize = 30,
                          maxBlockSize = 4000, reassignThreshold = 0, mergeCutHeight = 0.25,
                          saveTOMs = FALSE, numericLabels = TRUE, verbose = 0)
cor <- cor_backup

modules <- tibble(gene = colnames(input_mat), module = netwk$colors)
write.csv(modules, file.path(WG_DIR, "wgcna_modules.csv"), row.names = FALSE)
print(count(modules, module, name = "n_genes"))

svg(file.path(WG_DIR, "module_dendrogram.svg"), width = 10, height = 6)
plotDendroAndColors(netwk$dendrograms[[1]],
                    labels2colors(netwk$colors)[netwk$blockGenes[[1]]],
                    "Module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
dev.off()

## ---- 5. Gene traits ----------------------------------------------------------------------
gene_traits <- modules %>%
  left_join(cds_info, by = "gene") %>%
  rename(gc_content = gc) %>%
  mutate(avg_expression = rowMeans(tpm)[gene])

blast_ok <- file.exists(file.path("results", "annotation", paste0(SPECIES, "_vs_athal_blastp.tsv")))
go_ok    <- blast_ok && requireNamespace("org.At.tair.db", quietly = TRUE)

if (go_ok) {
  # Number of GO Biological Process terms of each gene's best Arabidopsis hit
  best_hit <- load_tair_map(n_hits = 1)
  go_bp <- AnnotationDbi::select(org.At.tair.db::org.At.tair.db, keys = unique(best_hit$TAIR),
                                 columns = c("GO", "ONTOLOGY"), keytype = "TAIR") %>%
    filter(ONTOLOGY == "BP") %>%
    distinct(TAIR, GO) %>%
    count(TAIR, name = "n_GO_terms")
  gene_traits <- gene_traits %>%
    left_join(best_hit, by = "gene") %>%
    left_join(go_bp, by = "TAIR") %>%
    mutate(n_GO_terms = coalesce(n_GO_terms, 0L)) %>%
    rename(best_arabidopsis_hit = TAIR)
} else {
  message("BLAST results or org.At.tair.db not available: n_GO_terms not computed")
}
write.csv(gene_traits, file.path(WG_DIR, "gene_traits.csv"), row.names = FALSE)

## ---- 6. GO enrichment of each module -----------------------------------------------------
if (go_ok && requireNamespace("clusterProfiler", quietly = TRUE)) {
  tair_map <- load_tair_map()
  valid    <- AnnotationDbi::keys(org.At.tair.db::org.At.tair.db, keytype = "TAIR")
  module_go <- map_dfr(split(modules$gene, modules$module), function(g) {
    tair <- intersect(unique(tair_map$TAIR[tair_map$gene %in% g]), valid)
    if (length(tair) < 5) return(NULL)
    as.data.frame(clusterProfiler::enrichGO(tair, OrgDb = org.At.tair.db::org.At.tair.db,
                                            keyType = "TAIR", ont = "BP", pAdjustMethod = "BH",
                                            pvalueCutoff = 0.05, qvalueCutoff = 0.05))
  }, .id = "module")
  write.csv(module_go, file.path(WG_DIR, "module_go_bp_enrichment.csv"), row.names = FALSE)

  if (nrow(module_go) > 0) {
    top <- module_go %>%
      group_by(module) %>%
      slice_min(p.adjust, n = 10, with_ties = FALSE) %>%
      ungroup() %>%
      mutate(Description = reorder(paste(Description, module, sep = "___"), -log10(p.adjust)))
    p <- ggplot(top, aes(Description, -log10(p.adjust))) +
      geom_col() +
      coord_flip() +
      scale_x_discrete(labels = function(x) sub("___.*$", "", x)) +
      facet_wrap(~ module, scales = "free_y") +
      labs(x = NULL, y = expression(-log[10]("adjusted P")),
           title = "Top GO Biological Process terms per WGCNA module") +
      theme_bw() +
      theme(axis.text.y = element_text(size = 7))
    ggsave(file.path(WG_DIR, "module_go_top_terms.pdf"), p, width = 16, height = 20)
  }
}
