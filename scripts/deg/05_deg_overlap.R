############################################################
# scripts/deg/05_deg_overlap.R
# How DEG sets change with phylogenetic distance:
#  - genes shared by all heterospecific crosses within progressively
#    broader clades, and their overlap with the conspecific cross
#  - pairwise Venn diagrams: conspecific vs. each heterospecific cross
#  - heatmap of log2 fold change for genes DE in any cross
#
#   Rscript scripts/deg/05_deg_overlap.R pedicularis
#   Rscript scripts/deg/05_deg_overlap.R mimulus
#
# Requires results/deg/<species>/res_list.rds and deg_list.rds (01_deseq2.R).
# Writes to results/deg/<species>/overlap/
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(pheatmap)
  library(VennDiagram)
})
prefer_dplyr()
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

OV_DIR <- file.path(RESULTS_DIR, "overlap")
dir.create(OV_DIR, showWarnings = FALSE)

# Nested clades of heterospecific pollen donors (treatment codes). A gene
# belongs to a clade's set if it is DE in every cross of that clade.
# P. bracteosa (PB) is left out of the Pedicularis groups, as in the
# original analysis (one replicate remains after outlier removal).
nested_groups <- list(
  pedicularis = list(
    "Pedicularis"                    = c("PPa"),
    "Pedicularis-Castilleja clade"   = c("PPa", "CM", "CS"),
    "Orobanchaceae"                  = c("PPa", "CM", "CS", "AF"),
    "Orobanchaceae-Phrymaceae clade" = c("PPa", "CM", "CS", "AF", "MG"),
    "Lamiales"                       = c("PPa", "CM", "CS", "AF", "MG", "PV")),
  mimulus = list(
    "Mimulus"                        = c("MT", "ME"),
    "Orobanchaceae-Phrymaceae clade" = c("MT", "ME", "PG"),
    "Lamiales"                       = c("MT", "ME", "PG", "PV"))
)[[SPECIES]]

res_list <- readRDS(file.path(RESULTS_DIR, "res_list.rds"))
deg_list <- load_deg_list()
genes    <- setNames(map(deg_list, "gene"), crosses$code)   # DEG IDs by treatment code
con      <- genes[[MATERNAL]]

## ---- 1. Nested clade overlap with the conspecific cross ---------------------------
group_genes <- map(nested_groups, ~ reduce(genes[.x], intersect))
in_any_group <- con %in% reduce(group_genes, union)

overlap <- bind_rows(
  tibble(group = "Conspecific",
         type  = c("Also in heterospecific groups", "Unique to conspecific"),
         count = c(sum(in_any_group), sum(!in_any_group))),
  imap_dfr(group_genes, ~ tibble(group = .y,
                                 type  = c("Also in conspecific", "Unique to group"),
                                 count = c(sum(.x %in% con), sum(!.x %in% con))))
) %>%
  mutate(group = factor(group, levels = c("Conspecific", names(nested_groups))))
print(overlap)
write.csv(overlap, file.path(OV_DIR, "nested_clade_overlap.csv"), row.names = FALSE)

p_bar <- ggplot(overlap, aes(group, count, fill = type)) +
  geom_col(width = 0.5) +
  geom_vline(xintercept = 1.5, linetype = "dashed") +
  scale_fill_manual(values = c("Unique to conspecific"         = "#B0B0B0",
                               "Also in heterospecific groups" = "#0072B2",
                               "Unique to group"               = "#009E73",
                               "Also in conspecific"           = "#0072B2")) +
  labs(x = NULL, y = "Number of DE genes", fill = NULL) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
save_svg(p_bar, "overlap/nested_clade_overlap.svg", width = 10, height = 6)

## ---- 2. Pairwise overlap: conspecific vs. each heterospecific cross --------------
con_label <- crosses$label[crosses$code == MATERNAL]
het <- crosses %>% filter(code != MATERNAL)

pairwise <- het %>%
  transmute(cross = label,
            conspecific_only   = map_int(code, ~ sum(!con %in% genes[[.x]])),
            shared             = map_int(code, ~ sum(con %in% genes[[.x]])),
            heterospecific_only = map_int(code, ~ sum(!genes[[.x]] %in% con)))
print(pairwise)
write.csv(pairwise, file.path(OV_DIR, "pairwise_overlap_with_conspecific.csv"), row.names = FALSE)

walk2(het$code, het$label, function(code, label) {
  v <- venn.diagram(setNames(list(con, genes[[code]]), c(con_label, label)), filename = NULL,
                    fill = c("#a6cee3", "#b2df8a"), alpha = 0.6, cex = 2, cat.cex = 1.6,
                    cat.pos = c(-20, 20), cat.dist = c(0.04, 0.04))
  svg(file.path(OV_DIR, paste0("venn_", con_label, "_vs_", label, ".svg")), width = 7, height = 7)
  grid::grid.newpage(); grid::grid.draw(v)
  dev.off()
})

## ---- 3. Heatmap of log2 fold change for genes DE in any cross ---------------------
any_de <- unique(unlist(genes))
lfc <- sapply(crosses$code, function(code) as.data.frame(res_list[[code]])[any_de, "log2FoldChange"])
dimnames(lfc) <- list(any_de, crosses$label)
lfc[is.na(lfc)] <- 0
lfc_scaled <- t(scale(t(lfc)))
lfc_scaled[is.na(lfc_scaled)] <- 0   # genes with identical values in every cross

svg(file.path(OV_DIR, "log2fc_heatmap.svg"), width = 7, height = 9)
pheatmap(lfc_scaled, cluster_rows = TRUE, cluster_cols = FALSE, show_rownames = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = paste0("Genes DE in any cross (n = ", length(any_de), "), row-scaled log2FC"))
dev.off()
