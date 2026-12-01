# Installs the R packages used in this repository.
# rjags also needs the JAGS program itself: https://mcmc-jags.sourceforge.io
cran <- c("dplyr", "tidyr", "tibble", "purrr", "ggplot2", "svglite", "pheatmap", "VennDiagram",
          "rjags", "coda", "loo",
          "glmmTMB", "GLMMadaptive", "emmeans", "multcomp",
          "WGCNA", "Hmsc",
          "ape", "phangorn", "phytools")
bioc <- c("DESeq2", "Biostrings", "msa", "clusterProfiler", "org.At.tair.db",
          "GO.db", "impute", "preprocessCore")   # the last three are WGCNA dependencies

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc)
missing_cran <- setdiff(cran, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran)
