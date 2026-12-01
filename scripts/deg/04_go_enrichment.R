############################################################
# scripts/deg/04_go_enrichment.R
# GO Biological Process enrichment of each cross's DEGs, using the
# closest Arabidopsis thaliana hits from BLASTp (clusterProfiler::enrichGO).
#
#   Rscript scripts/deg/04_go_enrichment.R pedicularis
#   Rscript scripts/deg/04_go_enrichment.R mimulus
#
# Requires: results/deg/<species>/deg_list.rds        (01_deseq2.R)
#           results/annotation/<species>_vs_athal_blastp.tsv
#                                                 (scripts/annotation/blast_to_arabidopsis.sh)
# Writes to results/deg/<species>/go/
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.At.tair.db)
})
prefer_dplyr()

GO_DIR <- file.path(RESULTS_DIR, "go")
dir.create(GO_DIR, showWarnings = FALSE)

# Background for the enrichment test. NULL = all annotated Arabidopsis genes
# (enrichGO default, as in the original analysis). Set to TRUE to use only
# the Arabidopsis hits of genes expressed in this experiment, which is the
# stricter choice.
USE_EXPRESSED_UNIVERSE <- FALSE

deg_list <- load_deg_list()
tair_map <- load_tair_map()
valid    <- keys(org.At.tair.db, keytype = "TAIR")

universe <- NULL
if (USE_EXPRESSED_UNIVERSE) {
  expressed <- rownames(readRDS(file.path(RESULTS_DIR, "dds.rds")))
  universe  <- intersect(unique(tair_map$TAIR[tair_map$gene %in% expressed]), valid)
}

## ---- Enrichment per cross ---------------------------------------------------------
go_all <- map_dfr(seq_len(nrow(crosses)), function(i) {
  cr   <- crosses$cross[i]
  tair <- intersect(unique(tair_map$TAIR[tair_map$gene %in% deg_list[[cr]]$gene]), valid)
  message(crosses$label[i], ": ", nrow(deg_list[[cr]]), " DEGs -> ", length(tair), " Arabidopsis genes")
  if (length(tair) < 10) return(NULL)

  args <- list(gene = tair, OrgDb = org.At.tair.db, keyType = "TAIR", ont = "BP",
               pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  if (!is.null(universe)) args$universe <- universe
  ego <- do.call(enrichGO, args)
  res <- as.data.frame(ego)
  if (nrow(res) == 0) return(NULL)
  res %>% mutate(cross = crosses$label[i], .before = 1)
})

write.csv(go_all, file.path(GO_DIR, "go_bp_enrichment_all_crosses.csv"), row.names = FALSE)
print(count(go_all, cross, name = "n_enriched_terms"))

## ---- Dot plot: top 10 terms per cross, conspecific cross's terms first ------------
if (nrow(go_all) > 0) {
  top <- go_all %>%
    group_by(cross) %>%
    slice_max(Count, n = 10, with_ties = FALSE) %>%
    ungroup()

  con_label <- crosses$label[crosses$code == MATERNAL]
  con_terms <- top %>% filter(cross == con_label) %>% arrange(desc(Count)) %>% pull(Description)
  y_order   <- unique(c(con_terms, top$Description))

  top <- top %>%
    mutate(Description = factor(Description, levels = rev(y_order)),
           cross       = factor(cross, levels = crosses$label))

  p_dot <- ggplot(top, aes(cross, Description, size = Count, colour = p.adjust)) +
    geom_point(alpha = 0.85) +
    scale_size(range = c(2, 8)) +
    scale_colour_viridis_c(option = "plasma", direction = -1) +
    labs(x = "Cross", y = "GO Biological Process",
         title = "Top 10 enriched GO BP terms per cross") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(GO_DIR, "go_bp_dotplot.svg"), p_dot, width = 10, height = 9)
}
