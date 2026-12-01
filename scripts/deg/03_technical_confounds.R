############################################################
# scripts/deg/03_technical_confounds.R
# Do replicate number, sequencing depth, or dispersion track
# genetic distance? (Table S4)
#
#   Rscript scripts/deg/03_technical_confounds.R pedicularis
#   Rscript scripts/deg/03_technical_confounds.R mimulus
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages(library(DESeq2))
prefer_dplyr()
# DESeq2 masks some dplyr verbs, so dplyr:: is used explicitly below

dds      <- readRDS(file.path(RESULTS_DIR, "dds.rds"))
res_list <- readRDS(file.path(RESULTS_DIR, "res_list.rds"))
dist_map <- load_distances()

treatment <- as.character(colData(dds)$treatment)
disp      <- mcols(dds)$dispersion   # results() rows are in the same order as dds rows

# Gene-wise dispersion is estimated once for the whole model, so only the
# genes called significant in each comparison vary between treatments.
tech_summary <- map_dfr(crosses$code, function(code) {
  res <- as.data.frame(res_list[[code]])
  sig <- which(!is.na(res$padj) & res$padj < MAIN_PADJ)
  sf  <- sizeFactors(dds)[treatment == code]
  tibble(code                  = code,
         n_reps                = length(sf),
         mean_size_factor      = mean(sf),
         sd_size_factor        = sd(sf),
         n_sig_genes           = length(sig),
         median_dispersion_sig = median(disp[sig], na.rm = TRUE),
         median_baseMean_sig   = median(res$baseMean[sig], na.rm = TRUE))
}) %>%
  dplyr::left_join(dist_map %>% dplyr::select(code, label, mean_distance), by = "code") %>%
  dplyr::arrange(mean_distance)

stopifnot(!any(is.na(tech_summary$mean_distance)), all(tech_summary$n_reps > 0))
print(tech_summary)
write.csv(tech_summary, file.path(RESULTS_DIR, "tableS4_technical_values.csv"), row.names = FALSE)

tech_vars <- c(n_reps                = "Replicate number",
               mean_size_factor      = "Mean size factor (sequencing depth proxy)",
               median_dispersion_sig = "Median dispersion (significant genes)",
               median_baseMean_sig   = "Median expression level (significant genes)")

tech_cor <- map_dfr(names(tech_vars), function(v) {
  ct <- tryCatch(suppressWarnings(cor.test(tech_summary$mean_distance, tech_summary[[v]],
                                           method = "spearman")),
                 error = function(e) NULL)   # e.g. a variable that is constant or mostly NA
  tibble(variable = tech_vars[[v]],
         rho      = if (is.null(ct)) NA_real_ else unname(ct$estimate),
         p_value  = if (is.null(ct)) NA_real_ else ct$p.value)
})
print(tech_cor)
write.csv(tech_cor, file.path(RESULTS_DIR, "tableS4_technical_correlations.csv"), row.names = FALSE)

if (any(tech_cor$p_value < 0.05, na.rm = TRUE)) {
  message("At least one technical variable is correlated with distance; report it:")
  print(dplyr::filter(tech_cor, p_value < 0.05))
} else {
  cat(sprintf(paste0(
    "\nGenetic distance was not significantly correlated with replicate number, size factor, ",
    "or dispersion or expression level of significant genes (all |rho| <= %.2f, all P >= %.2f; ",
    "Spearman correlation, n = %d comparisons).\n"),
    max(abs(tech_cor$rho), na.rm = TRUE), min(tech_cor$p_value, na.rm = TRUE), nrow(tech_summary)))
}
