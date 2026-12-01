############################################################
# scripts/deg/00_config.R
# Shared settings and helpers for the differential expression
# analyses. Sourced by every script in scripts/deg/.
#
# Run scripts from the repository root, naming the maternal species:
#   Rscript scripts/deg/01_deseq2.R pedicularis
#   Rscript scripts/deg/01_deseq2.R mimulus
# In an interactive session, set SPECIES <- "mimulus" before sourcing.
############################################################

# Helper functions call dplyr:: explicitly because DESeq2 (via S4Vectors)
# masks rename() and other dplyr verbs when it is loaded.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
})

## ---- Which maternal species ----------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
SPECIES <- if (length(args) >= 1) args[1] else if (exists("SPECIES")) SPECIES else "pedicularis"
SPECIES <- match.arg(SPECIES, c("pedicularis", "mimulus"))

## ---- Analysis settings ----------------------------------------------------
MAIN_PADJ <- 0.05    # DEG thresholds (Methods: padj < 0.05, |log2FC| > 2)
MAIN_LFC  <- 2
GRID_PADJ <- c(0.01, 0.05, 0.10)   # threshold sensitivity grid (Table S3)
GRID_LFC  <- c(1, 1.5, 2)

CHOSEN_FORM   <- "power"   # distance-decay model applied to all directions
CHOSEN_FAMILY <- "negbin"

## ---- Species-specific settings ---------------------------------------------
# code    = treatment level in data/rnaseq/sample_metadata.csv (pollen donor)
# label   = name used in figures and tables
# species = name in the distance file's `tip` column (spaces removed)
species_settings <- list(
  pedicularis = list(
    maternal   = "PG",
    counts     = "data/rnaseq/pedicularis_final_counts.txt",
    distances  = "data/phylogeny/genetic_distance_to_pg.csv",
    proteins   = "data/annotation/Pgroenlandica_proteins.fa.gz",
    cds        = "data/annotation/Pgroenlandica_cds.fa.gz",
    ortho_col  = "Pgroenlandica.protein",          # column in data/annotation/orthofinder_N1.tsv.gz
    # protein/transcript IDs (g1.t1, PG262426g1.t1) -> count-matrix gene IDs (PG262426g1)
    to_gene_id = function(x) {
      x <- sub("\\.t\\d+$", "", sub("\\s.*$", "", x))
      ifelse(startsWith(x, "PG262426"), x, paste0("PG262426", x))
    },
    crosses = tribble(
      ~code, ~label,   ~species,
      "PG",  "PGxPG",  "Pedicularisgroenlandica",
      "PB",  "PBxPG",  "Pedicularisbracteosa",
      "PPa", "PPAxPG", "Pedicularisparryi",
      "CM",  "CMxPG",  "Castillejaminiata",
      "CS",  "CSxPG",  "Castillejasulphurea",
      "AF",  "AFxPG",  "Aphyllonfasciculata",
      "MG",  "MGxPG",  "Mimulusguttatus",
      "PV",  "PVxPG",  "Prunellavulgaris")),
  mimulus = list(
    maternal   = "MG",
    counts     = "data/rnaseq/mimulus_final_counts.txt",
    distances  = "data/phylogeny/genetic_distance_to_mg.csv",
    proteins   = "data/annotation/Mguttatus_proteins.fa.gz",
    cds        = "data/annotation/Mguttatus_cds.fa.gz",
    ortho_col  = "Mguttatus.protein",
    # protein/transcript IDs (MgNONTOL.A0001.1.p, MgNONTOL.A0001.2.v4.0)
    # -> count-matrix gene IDs (MgNONTOL.A0001.v4.0)
    to_gene_id = function(x) sub("^(MgNONTOL\\.[^.]+)\\..*$", "\\1.v4.0", sub("\\s.*$", "", x)),
    crosses = tribble(
      ~code, ~label,   ~species,
      "MG",  "MGxMG",  "Mimulusguttatus",
      "MT",  "MTxMG",  "Mimulustilingii",
      "ME",  "MExMG",  "Mimuluseastwoodiae",
      "PG",  "PGxMG",  "Pedicularisgroenlandica",
      "PV",  "PVxMG",  "Prunellavulgaris"))
)

SP       <- species_settings[[SPECIES]]
MATERNAL <- SP$maternal
crosses  <- SP$crosses %>%
  dplyr::mutate(cross = paste0(tolower(code), "x", tolower(MATERNAL)))  # e.g. pgxpg, as in older objects

RESULTS_DIR <- file.path("results", "deg", SPECIES)   # tables, figures, saved objects
FIT_DIR     <- file.path(RESULTS_DIR, "fits")          # cached JAGS fits
dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Genetic distances -------------------------------------------------------
# The distance file needs mean_distance plus either a `code` column (treatment
# codes above) or a `tip` column (species names, spaces allowed).
load_distances <- function(file = SP$distances) {
  if (!file.exists(file)) stop("Distance file not found: ", file, " (see README, 'Inputs to add')")
  d <- read.csv(file)
  if (!"code" %in% names(d)) {
    d <- d %>%
      dplyr::mutate(species = gsub(" ", "", tip)) %>%
      dplyr::inner_join(dplyr::select(crosses, code, species), by = "species")
  }
  d <- d %>% dplyr::select(code, mean_distance)
  if (!MATERNAL %in% d$code) d <- dplyr::bind_rows(d, tibble(code = MATERNAL, mean_distance = 0))
  out <- crosses %>% dplyr::left_join(d, by = "code")
  if (any(is.na(out$mean_distance)))
    stop("No distance for: ", paste(out$code[is.na(out$mean_distance)], collapse = ", "))
  out
}

## ---- DEG helpers -------------------------------------------------------------
# Significant genes from one DESeq2 results object
filter_degs <- function(res, padj_cut = MAIN_PADJ, lfc_cut = MAIN_LFC) {
  as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    dplyr::filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) > lfc_cut)
}

# Up / down / total DEG counts per cross, long format (one row per cross x direction)
build_deg_counts <- function(res_list, dist_map, padj_cut = MAIN_PADJ, lfc_cut = MAIN_LFC,
                             exclude_conspecific = FALSE) {
  codes <- names(res_list)
  if (exclude_conspecific) codes <- setdiff(codes, MATERNAL)
  map_dfr(codes, function(code) {
    degs <- filter_degs(res_list[[code]], padj_cut, lfc_cut)
    tibble(code  = code,
           up    = sum(degs$log2FoldChange > 0),
           down  = sum(degs$log2FoldChange < 0),
           total = nrow(degs))
  }) %>%
    dplyr::left_join(dist_map %>% dplyr::select(code, cross, label, mean_distance), by = "code") %>%
    tidyr::pivot_longer(c(up, down, total), names_to = "direction", values_to = "count")
}

save_svg <- function(plot, name, width = 7, height = 5) {
  ggsave(file.path(RESULTS_DIR, name), plot, width = width, height = height,
         units = "in", device = "svg")
}

## ---- Annotation helpers ---------------------------------------------------------
N_TAIR_HITS <- 5   # Arabidopsis hits kept per gene (top hits by bitscore), as in the original GO analysis

# Gene -> Arabidopsis locus (TAIR ID) table from scripts/annotation/blast_to_arabidopsis.sh
load_tair_map <- function(species = SPECIES, n_hits = N_TAIR_HITS) {
  f <- file.path("results", "annotation", paste0(species, "_vs_athal_blastp.tsv"))
  if (!file.exists(f)) stop("Missing ", f, "; run scripts/annotation/blast_to_arabidopsis.sh first")
  to_gene <- species_settings[[species]]$to_gene_id
  read.delim(f, header = FALSE,
             col.names = c("qseqid", "sseqid", "pident", "length", "evalue", "bitscore")) %>%
    dplyr::mutate(gene = to_gene(qseqid),
                  TAIR = ifelse(grepl("AT[1-5]G[0-9]{5}", sseqid),
                                sub("^.*?(AT[1-5]G[0-9]{5}).*$", "\\1", sseqid), NA)) %>%
    dplyr::arrange(gene, dplyr::desc(bitscore)) %>%
    dplyr::group_by(gene) %>%
    dplyr::slice_head(n = n_hits) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(TAIR)) %>%
    dplyr::distinct(gene, TAIR)
}

# DEG tables saved by 01_deseq2.R, named by cross (pgxpg, ...)
load_deg_list <- function(species = SPECIES) {
  f <- file.path("results", "deg", species, "deg_list.rds")
  if (!file.exists(f)) stop("Missing ", f, "; run scripts/deg/01_deseq2.R ", species, " first")
  readRDS(f)
}

## ---- Count matrix and sample metadata -------------------------------------------------
# Raw featureCounts matrix (genes x samples) for the samples marked include = TRUE
read_count_matrix <- function(species = SPECIES) {
  counts <- read.table(species_settings[[species]]$counts, header = TRUE, skip = 1, row.names = 1,
                       check.names = FALSE, comment.char = "")
  counts <- counts[, -(1:5)]   # drop Chr, Start, End, Strand, Length
  colnames(counts) <- sub("_Aligned.sortedByCoord.out.bam$", "", colnames(counts))
  meta <- read_sample_metadata(species)
  stopifnot(all(meta$sample_id %in% colnames(counts)))
  as.matrix(counts[, meta$sample_id])
}

read_sample_metadata <- function(species = SPECIES, included_only = TRUE) {
  meta <- read.csv("data/rnaseq/sample_metadata.csv") %>%
    dplyr::filter(maternal_species == species)
  if (included_only) meta <- dplyr::filter(meta, include)
  meta
}

# Bioconductor packages (S4Vectors, Biostrings, AnnotationDbi) mask several
# dplyr verbs. Scripts call this after loading them so the dplyr versions win.
prefer_dplyr <- function() {
  verbs <- c("select", "rename", "filter", "mutate", "transmute", "count", "arrange", "desc",
             "distinct", "group_by", "ungroup", "summarise", "slice", "slice_max", "slice_min",
             "first", "last", "n", "left_join", "inner_join")
  for (v in verbs) assign(v, getExportedValue("dplyr", v), envir = globalenv())
}
