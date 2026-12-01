############################################################
# scripts/deg/06_orthogroups.R
# Compares DEGs between the two maternal species using OrthoFinder
# orthogroups, and checks overlap with Arabidopsis genes with
# experimentally validated pollination / pollen-pistil functions.
#
#   Rscript scripts/deg/06_orthogroups.R
#
# Requires results/deg/pedicularis/ and results/deg/mimulus/ from 01_deseq2.R.
# Inputs: data/annotation/orthofinder_N1.tsv.gz   hierarchical orthogroups (HOGs)
#                                                 at the node joining the two species
#         data/annotation/Orthogroups.tsv.gz      orthogroups including A. thaliana
#                                                 (needed for part 2 only)
#         data/annotation/Arabidopsis_pollen_pistil_genes_TAIR.csv
# Writes to results/orthogroups/
############################################################

SPECIES <- "pedicularis"   # only used to load the shared settings
source("scripts/deg/00_config.R")

OUT <- file.path("results", "orthogroups")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Long table of orthogroup membership: one row per group x species x gene,
# with protein/transcript IDs converted to the count-matrix gene IDs
membership <- function(tab, group_col) {
  map_dfr(c("pedicularis", "mimulus"), function(sp) {
    s <- species_settings[[sp]]
    tab %>%
      dplyr::select(group = all_of(group_col), members = all_of(s$ortho_col)) %>%
      dplyr::filter(!is.na(members), members != "") %>%
      tidyr::separate_rows(members, sep = ",\\s*") %>%
      dplyr::transmute(group, species = sp, gene = s$to_gene_id(members)) %>%
      dplyr::distinct()
  })
}

degs <- list(pedicularis = load_deg_list("pedicularis"),
             mimulus     = load_deg_list("mimulus"))

# DEG gene IDs for a set of treatment codes (union across crosses)
deg_genes <- function(sp, codes) {
  maternal <- species_settings[[sp]]$maternal
  unique(unlist(map(paste0(tolower(codes), "x", tolower(maternal)), ~ degs[[sp]][[.x]]$gene)))
}

## ---- 1. Do analogous crosses in the two species involve the same HOGs? -------------
n1 <- read.delim(gzfile("data/annotation/orthofinder_N1.tsv.gz"), check.names = FALSE,
                 colClasses = "character")
hog_long <- membership(n1, "HOG")

# Analogous cross types: treatment codes in P. groenlandica (PG) and M. guttatus (MG) pistils
comparisons <- tribble(
  ~comparison,                       ~pedicularis,       ~mimulus,
  "Conspecific",                     list("PG"),         list("MG"),
  "Intrageneric",                    list(c("PB", "PPa")), list(c("MT", "ME")),
  "Reciprocal interfamily (PG x MG)", list("MG"),        list("PG"),
  "Shared donor (P. vulgaris)",      list("PV"),         list("PV")
)

hog_overlap <- pmap_dfr(comparisons, function(comparison, pedicularis, mimulus) {
  g_pg <- deg_genes("pedicularis", pedicularis[[1]])
  g_mg <- deg_genes("mimulus", mimulus[[1]])
  h_pg <- unique(hog_long$group[hog_long$species == "pedicularis" & hog_long$gene %in% g_pg])
  h_mg <- unique(hog_long$group[hog_long$species == "mimulus"     & hog_long$gene %in% g_mg])
  shared <- intersect(h_pg, h_mg)
  tibble(comparison,
         pedicularis_crosses = paste(pedicularis[[1]], collapse = "+"),
         mimulus_crosses     = paste(mimulus[[1]], collapse = "+"),
         pedicularis_DEGs = length(g_pg), pedicularis_DEGs_in_HOGs = sum(g_pg %in% hog_long$gene),
         mimulus_DEGs     = length(g_mg), mimulus_DEGs_in_HOGs     = sum(g_mg %in% hog_long$gene),
         pedicularis_HOGs = length(h_pg), mimulus_HOGs = length(h_mg), shared_HOGs = length(shared),
         pedicularis_DEGs_in_shared_HOGs =
           sum(g_pg %in% hog_long$gene[hog_long$species == "pedicularis" & hog_long$group %in% shared]),
         mimulus_DEGs_in_shared_HOGs =
           sum(g_mg %in% hog_long$gene[hog_long$species == "mimulus" & hog_long$group %in% shared]))
})
print(hog_overlap)
write.csv(hog_overlap, file.path(OUT, "hog_overlap_between_species.csv"), row.names = FALSE)

suppressPackageStartupMessages(library(VennDiagram))
prefer_dplyr()
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
pwalk(hog_overlap, function(comparison, pedicularis_HOGs, mimulus_HOGs, shared_HOGs, ...) {
  svg(file.path(OUT, paste0("hog_venn_", gsub("[^A-Za-z]+", "_", comparison), ".svg")), 7, 7)
  grid::grid.newpage()
  draw.pairwise.venn(pedicularis_HOGs, mimulus_HOGs, shared_HOGs,
                     category = c("P. groenlandica pistils", "M. guttatus pistils"),
                     fill = c("red", "blue"), alpha = 0.5, cex = 2, cat.cex = 1.2,
                     cat.pos = c(-20, 20), ind = TRUE)
  dev.off()
})

## ---- 2. DEGs in orthogroups with Arabidopsis pollen-pistil genes ----------------------
og_file <- "data/annotation/Orthogroups.tsv.gz"
if (!file.exists(og_file)) {
  message("Skipping part 2: ", og_file, " not found (OrthoFinder Orthogroups.tsv with A. thaliana)")
} else {
  og <- read.delim(gzfile(og_file), check.names = FALSE, colClasses = "character")

  pollen_tair <- read.csv("data/annotation/Arabidopsis_pollen_pistil_genes_TAIR.csv",
                          check.names = FALSE) %>%
    dplyr::mutate(TAIR = sub("^.*?(AT[1-5CM]G[0-9]{5}).*$", "\\1", Locus))

  at_long <- og %>%
    dplyr::select(group = Orthogroup, members = Athaliana.protein) %>%
    dplyr::filter(members != "") %>%
    tidyr::separate_rows(members, sep = ",\\s*") %>%
    dplyr::transmute(group, TAIR = sub("\\.\\d+$", "", sub("\\s.*$", "", members))) %>%
    dplyr::distinct()
  pollen_ogs <- unique(at_long$group[at_long$TAIR %in% pollen_tair$TAIR])
  og_long <- membership(og, "Orthogroup")

  # Per cross: how many DEGs fall in orthogroups that contain an Arabidopsis pollen-pistil gene
  pollen_summary <- map_dfr(c("pedicularis", "mimulus"), function(sp) {
    imap_dfr(degs[[sp]], function(d, cross) {
      in_og <- og_long$gene[og_long$species == sp & og_long$group %in% pollen_ogs]
      tibble(species = sp, cross = cross, total_DEGs = n_distinct(d$gene),
             pollen_DEGs = sum(unique(d$gene) %in% in_og))
    })
  }) %>% dplyr::mutate(prop_pollen = pollen_DEGs / total_DEGs)
  print(pollen_summary)
  write.csv(pollen_summary, file.path(OUT, "pollen_pistil_ortholog_DEGs_by_cross.csv"), row.names = FALSE)

  # Per Arabidopsis gene: its orthogroup, members in each species, and the crosses where they are DE
  de_crosses <- function(sp, genes) {
    hits <- names(degs[[sp]])[map_lgl(degs[[sp]], ~ any(genes %in% .x$gene))]
    if (length(hits) == 0) NA_character_ else paste(hits, collapse = ",")
  }
  pollen_table <- at_long %>%
    dplyr::filter(TAIR %in% pollen_tair$TAIR) %>%
    dplyr::left_join(dplyr::select(pollen_tair, TAIR, Description, `Other Name(Type)`), by = "TAIR") %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      pg_genes   = paste(og_long$gene[og_long$species == "pedicularis" & og_long$group == group], collapse = ","),
      mg_genes   = paste(og_long$gene[og_long$species == "mimulus"     & og_long$group == group], collapse = ","),
      pg_DE_in   = de_crosses("pedicularis", strsplit(pg_genes, ",")[[1]]),
      mg_DE_in   = de_crosses("mimulus",     strsplit(mg_genes, ",")[[1]])) %>%
    dplyr::ungroup() %>%
    dplyr::rename(orthogroup = group)
  write.csv(pollen_table, file.path(OUT, "arabidopsis_pollen_pistil_genes_orthologs_DE.csv"), row.names = FALSE)
}
