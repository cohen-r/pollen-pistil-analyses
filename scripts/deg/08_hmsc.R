############################################################
# scripts/deg/08_hmsc.R
# Hierarchical Bayesian model of gene expression (variance-stabilized
# counts) as a function of phylogenetic distance between pollen donor and
# maternal species, with gene traits (co-expression module, coding length,
# GC content, number of GO terms) informing how genes respond (Hmsc).
#
#   Rscript scripts/deg/08_hmsc.R pedicularis
#
# Requires results/deg/<species>/dds.rds (01_deseq2.R) and
#          results/deg/<species>/wgcna/gene_traits.csv (07_wgcna_gene_traits.R)
# Writes to results/deg/<species>/hmsc/
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(Hmsc)
})
prefer_dplyr()

HM_DIR <- file.path(RESULTS_DIR, "hmsc")
dir.create(HM_DIR, showWarnings = FALSE)

## ---- Settings -------------------------------------------------------------------------
# Which genes to model. "degs" = genes DE in any cross (a few thousand genes);
# "all" = every gene with complete traits (~20,000 genes; days of run time).
GENE_SET <- "degs"
MCMC <- list(samples = 1000, thin = 10, transient = 500, nChains = 2)

## ---- 1. Expression matrix (samples x genes) -------------------------------------------
dds <- readRDS(file.path(RESULTS_DIR, "dds.rds"))
vst_mat <- assay(varianceStabilizingTransformation(dds, blind = TRUE))

# No-pollen controls have no pollen donor, so no phylogenetic distance:
# the model uses the pollinated samples only.
meta <- as.data.frame(colData(dds)) %>%
  dplyr::mutate(treatment = as.character(treatment)) %>%
  dplyr::filter(treatment != "control") %>%
  dplyr::left_join(load_distances() %>% dplyr::select(code, mean_distance),
                   by = c("treatment" = "code"))
stopifnot(!any(is.na(meta$mean_distance)))

## ---- 2. Gene traits ---------------------------------------------------------------------
traits <- read.csv(file.path(RESULTS_DIR, "wgcna", "gene_traits.csv"))
stopifnot("n_GO_terms" %in% names(traits))
traits <- traits %>%
  dplyr::distinct(gene, .keep_all = TRUE) %>%
  dplyr::filter(gene %in% rownames(vst_mat),
                !is.na(module), !is.na(length), !is.na(gc_content), !is.na(n_GO_terms))

genes <- traits$gene
if (GENE_SET == "degs") genes <- intersect(genes, unique(unlist(map(load_deg_list(), "gene"))))
message("Modelling ", length(genes), " genes across ", nrow(meta), " samples")

Y  <- t(vst_mat[genes, meta$sample_id])
Tr <- traits[match(genes, traits$gene), ] %>%
  dplyr::transmute(module = factor(module), length = log10(length), gc_content, n_GO_terms)
rownames(Tr) <- genes

## ---- 3. Model ------------------------------------------------------------------------------
X <- data.frame(genetic_distance = meta$mean_distance,
                log_library_size = log(colSums(counts(dds))[meta$sample_id]))

study_design <- data.frame(sample = factor(meta$sample_id))
rL <- HmscRandomLevel(units = study_design$sample)

m <- Hmsc(Y = Y, XData = X, XFormula = ~ genetic_distance + log_library_size,
          TrData = Tr, TrFormula = ~ module + length + gc_content + n_GO_terms,
          studyDesign = study_design, ranLevels = list(sample = rL), distr = "normal")

set.seed(2025)
m <- sampleMcmc(m, samples = MCMC$samples, thin = MCMC$thin, transient = MCMC$transient,
                nChains = MCMC$nChains, nParallel = MCMC$nChains, verbose = 100)
saveRDS(m, file.path(HM_DIR, paste0("hmsc_model_", GENE_SET, ".rds")))

## ---- 4. Convergence -----------------------------------------------------------------------
post <- convertToCodaObject(m)
conv <- tibble(parameter = c("Beta", "Gamma"),
               median_ESS  = c(median(coda::effectiveSize(post$Beta)),
                               median(coda::effectiveSize(post$Gamma))),
               median_Rhat = c(median(coda::gelman.diag(post$Beta, multivariate = FALSE)$psrf[, 1]),
                               median(coda::gelman.diag(post$Gamma, multivariate = FALSE)$psrf[, 1])))
print(conv)
write.csv(conv, file.path(HM_DIR, "convergence.csv"), row.names = FALSE)

## ---- 5. Results ----------------------------------------------------------------------------
# Gene-specific responses to phylogenetic distance
beta <- getPostEstimate(m, parName = "Beta")
gene_response <- tibble(gene              = colnames(Y),
                        module            = Tr$module,
                        beta_distance     = beta$mean["genetic_distance", ],
                        support_positive  = beta$support["genetic_distance", ]) %>%
  dplyr::mutate(direction = dplyr::case_when(support_positive > 0.95 ~ "increases with distance",
                                             support_positive < 0.05 ~ "decreases with distance",
                                             TRUE ~ "no clear response"))
write.csv(gene_response, file.path(HM_DIR, "gene_responses_to_distance.csv"), row.names = FALSE)
print(dplyr::count(gene_response, direction))

# Do gene traits explain which genes respond to distance? (Gamma: trait effects on Beta)
gamma <- getPostEstimate(m, parName = "Gamma")
trait_names <- colnames(m$Tr)
gamma_tab <- tibble(trait            = trait_names,
                    gamma_distance   = gamma$mean["genetic_distance", ],
                    support_positive = gamma$support["genetic_distance", ])
write.csv(gamma_tab, file.path(HM_DIR, "trait_effects_on_distance_response.csv"), row.names = FALSE)
print(gamma_tab)

# Variance partitioning among predictors and the sample-level random effect
vp <- computeVariancePartitioning(m)
vp_tab <- as.data.frame(t(vp$vals)) %>% rownames_to_column("gene")
write.csv(vp_tab, file.path(HM_DIR, "variance_partitioning.csv"), row.names = FALSE)
cat("Proportion of variance explained by traits for each predictor:\n")
print(vp$R2T$Beta)

p_beta <- ggplot(gene_response, aes(beta_distance, fill = direction)) +
  geom_histogram(bins = 60) +
  labs(x = "Posterior mean effect of phylogenetic distance on expression", y = "Genes") +
  theme_minimal()
ggsave(file.path(HM_DIR, "distance_effects_histogram.svg"), p_beta, width = 7, height = 4.5)
