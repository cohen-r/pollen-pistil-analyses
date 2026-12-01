############################################################
# scripts/phylogeny/01_time_calibrated_tree.R
# Time-calibrated ITS phylogeny and patristic distances between each
# pollen donor and the maternal species.
#
#   Rscript scripts/phylogeny/01_time_calibrated_tree.R
#
# Steps, run separately for the two maternal species (each with its own
# set of calibrations):
#   1. align ITS sequences (msa), ML tree from an NJ start (phangorn, GTR+I+G)
#   2. root on Prunella vulgaris
#   3. penalized-likelihood dating (ape::chronos, relaxed clock, lambda = 0.5)
#      with node-age bounds from TimeTree.org, repeated N_RUNS times
#   4. mean and 95% interval of patristic distance to the maternal species
#      across runs; mean-branch-length tree for figures
#
# Input:   data/phylogeny/its_sequences.fasta (one ITS sequence per species)
# Outputs: results/phylogeny/genetic_distance_to_{pg,mg}.csv, *_mean_tree.nwk, *_mean_tree.svg
#
# The distance files used in the analyses are in data/rnaseq/; this script
# documents how they were made and writes its own copies to results/phylogeny/.
############################################################

suppressPackageStartupMessages({
  library(Biostrings)
  library(msa)
  library(phangorn)
  library(ape)
  library(phytools)
  library(dplyr)
  library(tidyr)
})

OUT <- "results/phylogeny"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N_RUNS <- 1000

# Node-age bounds (Mya, TimeTree.org); each node is the MRCA of the two tips
calib_pedicularis_set <- tribble(
  ~tip1,               ~tip2,                     ~age_min, ~age_max,
  "Prunellavulgaris",  "Mimulusguttatus",         44.3,     70.3,
  "Mimulusguttatus",   "Pedicularisgroenlandica", 0.0001,   68.8,
  "Pedicularisgroenlandica", "Aphyllonfasciculata", 22.3,   46.1,
  "Pedicularisgroenlandica", "Castillejaminiata",   0.5,    33.3)

calib_mimulus_set <- tribble(
  ~tip1,               ~tip2,                     ~age_min, ~age_max,
  "Prunellavulgaris",  "Pedicularisgroenlandica", 44.3,     70.3,
  "Mimulusguttatus",   "Pedicularisgroenlandica", 0.0001,   68.8,
  "Pedicularisgroenlandica", "Aphyllonfasciculata", 22.3,   46.1,
  "Castillejaminiata", "Pedicularisgroenlandica", 0.5,      33.3,
  "Castillejasulphurea", "Pedicularisgroenlandica", 0.5,    33.3)

## ---- Functions ------------------------------------------------------------------------------
ml_tree <- function(fasta, outgroup = "Prunellavulgaris") {
  seqs <- readDNAStringSet(fasta)
  names(seqs) <- gsub(" ", "", names(seqs))
  aln  <- msaConvert(msa(seqs, type = "dna"), type = "phangorn::phyDat")
  fit  <- pml(NJ(dist.ml(aln)), aln)
  fit  <- optim.pml(fit, model = "GTR", optInv = TRUE, optGamma = TRUE, optEdge = TRUE,
                    control = pml.control(trace = 0))
  root(fit$tree, outgroup = outgroup, resolve.root = TRUE)
}

dated_trees <- function(tree, calib, n_runs = N_RUNS) {
  nodes <- mapply(function(a, b) getMRCA(tree, c(a, b)), calib$tip1, calib$tip2)
  cal   <- makeChronosCalib(tree, node = nodes, age.min = calib$age_min, age.max = calib$age_max)
  ctrl  <- chronos.control(niter = 1000, eps = 1e-12)
  trees <- lapply(seq_len(n_runs), function(i) {
    set.seed(i)
    tryCatch({
      dated <- NULL
      invisible(capture.output(   # chronos prints progress for every run
        dated <- chronos(tree, lambda = 0.5, model = "relaxed", calibration = cal, control = ctrl)))
      dated
    }, error = function(e) NULL)
  })
  ok <- Filter(Negate(is.null), trees)
  message(length(ok), " of ", n_runs, " chronos runs succeeded")
  ok
}

distance_summary <- function(trees, target) {
  d <- sapply(trees, function(t) cophenetic.phylo(t)[, target])
  tibble(tip = rownames(d), as.data.frame(d)) %>%
    pivot_longer(-tip, values_to = "distance") %>%
    filter(tip != target) %>%
    group_by(tip) %>%
    summarise(mean_distance = mean(distance),
              lower_CI = quantile(distance, 0.025),
              upper_CI = quantile(distance, 0.975), .groups = "drop")
}

mean_time_tree <- function(trees) {
  ref  <- trees[[1]]
  same <- sapply(trees, function(t) isTRUE(all.equal.phylo(ref, t, use.edge.length = FALSE)))
  message(round(100 * mean(same)), "% of dated trees share the reference topology")
  tt <- trees[same]
  mt <- consensus.edges(tt, method = "mean")
  edges <- sapply(tt, `[[`, "edge.length")
  mt$edge.length   <- rowMeans(edges)
  mt$edge.CI.lower <- apply(edges, 1, quantile, 0.025)
  mt$edge.CI.upper <- apply(edges, 1, quantile, 0.975)
  mt
}

run_set <- function(fasta, calib, target, label) {
  message("=== ", label, " ===")
  tree  <- ml_tree(fasta)
  trees <- dated_trees(tree, calib)
  write.csv(distance_summary(trees, target),
            file.path(OUT, paste0("genetic_distance_to_", label, ".csv")), row.names = FALSE)
  mt <- mean_time_tree(trees)
  write.tree(mt, file.path(OUT, paste0(label, "_mean_tree.nwk")))
  svg(file.path(OUT, paste0(label, "_mean_tree.svg")), width = 7, height = 5)
  plot(mt, cex = 0.8); axisPhylo()
  dev.off()
}

## ---- Run ---------------------------------------------------------------------------------------
run_set("data/phylogeny/its_sequences.fasta", calib_pedicularis_set,
        target = "Pedicularisgroenlandica", label = "pg")
run_set("data/phylogeny/its_sequences.fasta", calib_mimulus_set,
        target = "Mimulusguttatus", label = "mg")
