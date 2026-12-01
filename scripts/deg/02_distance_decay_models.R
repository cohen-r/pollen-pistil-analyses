############################################################
# scripts/deg/02_distance_decay_models.R
# DEG count ~ phylogenetic distance: candidate models, model
# comparison (Table S2), figures, and threshold sensitivity (Table S3).
#
#   Rscript scripts/deg/02_distance_decay_models.R pedicularis
#   Rscript scripts/deg/02_distance_decay_models.R mimulus
#   Rscript scripts/deg/02_distance_decay_models.R pedicularis exclude_conspecific
#
# Requires results/deg/<species>/res_list.rds from 01_deseq2.R.
#
# Every JAGS fit is saved to results/deg/<species>/fits/<name>.rds the first time it
# runs. Later runs load the saved fit instead of refitting, as long as
# the data and MCMC settings are unchanged (set REFIT <- TRUE to force).
############################################################

source("scripts/deg/00_config.R")
suppressPackageStartupMessages({
  library(rjags)
  library(coda)
  library(loo)
})

## ---- Settings for this run ---------------------------------------------------
# Add "exclude_conspecific" on the command line (or set TRUE) to drop the conspecific
# (distance 0) point; outputs then get a "noCon_" prefix instead of "full_"
EXCLUDE_CONSPECIFIC <- "exclude_conspecific" %in% commandArgs(trailingOnly = TRUE)
REFIT      <- FALSE   # TRUE = ignore cached fits and refit everything
RUN_GRID   <- TRUE    # FALSE = skip the threshold sensitivity grid
SEED       <- 2025

MAIN_MCMC <- list(n.chains = 4, n.adapt = 2000, n.update = 2000, n.iter = 5000)
GRID_MCMC <- list(n.chains = 4, n.adapt = 2000, n.update = 1000, n.iter = 2000)

forms      <- c("power", "exp", "linear", "hill", "constant")  # constant = no distance effect
families   <- c("pois", "negbin")
directions <- c("up", "down", "total")

run_tag <- if (EXCLUDE_CONSPECIFIC) "noCon" else "full"
out     <- function(name) file.path(RESULTS_DIR, paste0(run_tag, "_", name))

res_list <- readRDS(file.path(RESULTS_DIR, "res_list.rds"))
dist_map <- load_distances()

## =============================================================================
## 1. Model definitions
## =============================================================================
param_names <- function(form, family) {
  base <- switch(form,
                 power = c("a", "b"), exp = c("a", "b"), linear = c("a", "b"),
                 hill = c("a", "h", "n"), constant = "a")
  if (family == "negbin") c(base, "r") else base
}

jags_code <- function(form, family) {
  mean_code <- switch(form,
    power    = "mu[i] <- a * (x[i] + 1e-5)^(-b)",
    exp      = "mu[i] <- a * exp(-b * x[i])",
    linear   = "raw[i] <- a - b * x[i]
    mu[i] <- raw[i] * step(raw[i] - 1e-6) + 1e-6 * (1 - step(raw[i] - 1e-6))",
    hill     = "mu[i] <- a / (1 + (x[i] / h)^n)",
    constant = "mu[i] <- a")
  prior_code <- switch(form,
    power    = "b ~ dunif(0, 5)",
    exp      = "b ~ dunif(0, b_upper)",
    linear   = "b ~ dunif(0, 5000)",
    hill     = "h ~ dunif(0, 10000)\n  n ~ dunif(0.1, 10)",
    constant = "")
  lik_code <- if (family == "pois") {
    "y[i] ~ dpois(mu[i])
    loglik[i] <- logdensity.pois(y[i], mu[i])"
  } else {
    "p[i] <- r / (r + mu[i])
    y[i] ~ dnegbin(p[i], r)
    loglik[i] <- logdensity.negbin(y[i], p[i], r)"
  }
  paste0("model {\n  for (i in 1:N) {\n    ", mean_code, "\n    ", lik_code, "\n  }\n",
         "  a ~ dunif(0, a_upper)\n  ", prior_code, "\n",
         if (family == "negbin") "  r ~ dunif(0, 50)\n" else "", "}\n")
}

# Mean function for a matrix of parameter draws P (rows = draws); returns draws x length(x)
compute_mu <- function(form, x, P) {
  m <- vapply(x, function(xi) switch(form,
    power    = P[, "a"] * (xi + 1e-5)^(-P[, "b"]),
    exp      = P[, "a"] * exp(-P[, "b"] * xi),
    linear   = pmax(P[, "a"] - P[, "b"] * xi, 1e-6),
    hill     = P[, "a"] / (1 + (xi / P[, "h"])^P[, "n"]),
    constant = P[, "a"]), numeric(nrow(P)))
  matrix(m, nrow = nrow(P))
}

## =============================================================================
## 2. Fitting, with caching
## =============================================================================
fit_one <- function(y, x, form, family, mcmc, seed) {
  set.seed(seed)
  y_mean <- max(mean(y), 1)
  x_max  <- max(x)
  data <- list(N = length(y), y = y, x = x,
               a_upper = max(5000, 10 * max(y)),          # 5000 unless counts are very large
               b_upper = max(6 / max(x_max, 1e-6), 5))    # only used by exp
  if (form != "exp") data$b_upper <- NULL
  if (form == "constant") data$x <- NULL

  inits <- lapply(seq_len(mcmc$n.chains), function(ch) {
    i <- switch(form,
      power    = list(a = runif(1, y_mean, y_mean * 5), b = runif(1, 0.1, 1)),
      exp      = list(a = runif(1, y_mean, y_mean * 5), b = runif(1, 0, 1 / max(x_max, 1))),
      linear   = list(a = runif(1, y_mean, y_mean * 5), b = runif(1, 0, 1)),
      hill     = list(a = runif(1, y_mean, y_mean * 5), h = runif(1, x_max * 0.1, x_max),
                      n = runif(1, 0.5, 2)),
      constant = list(a = runif(1, y_mean * 0.5, y_mean * 2)))
    if (family == "negbin") i$r <- runif(1, 1, 10)
    c(i, list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed + ch))
  })

  params <- param_names(form, family)
  m <- jags.model(textConnection(jags_code(form, family)), data = data, inits = inits,
                  n.chains = mcmc$n.chains, n.adapt = mcmc$n.adapt, quiet = TRUE)
  update(m, mcmc$n.update, progress.bar = "none")
  samples <- coda.samples(m, c(params, "loglik"), n.iter = mcmc$n.iter, progress.bar = "none")

  # Only plain R objects are kept, so the fit saves and reloads with saveRDS/readRDS
  list(samples = samples, params = params, form = form, family = family,
       y = y, x = x, mcmc = mcmc)
}

fit_or_load <- function(name, y, x, form, family, mcmc) {
  file <- file.path(FIT_DIR, paste0(name, ".rds"))
  if (!REFIT && file.exists(file)) {
    fit <- readRDS(file)
    if (identical(fit$y, y) && identical(fit$x, x) && identical(fit$mcmc, mcmc)) return(fit)
    message("  cached fit ", name, " is out of date; refitting")
  }
  fit <- fit_one(y, x, form, family, mcmc, seed = SEED + sum(utf8ToInt(name)))
  saveRDS(fit, file)
  fit
}

## =============================================================================
## 3. Fit diagnostics and metrics
## =============================================================================
get_loo <- function(fit) {
  ll <- as.matrix(fit$samples)
  ll <- ll[, grep("^loglik\\[", colnames(ll)), drop = FALSE]
  chain_id <- rep(seq_len(nchain(fit$samples)), each = niter(fit$samples))
  r_eff <- relative_eff(exp(ll), chain_id = chain_id)
  list(loo  = suppressWarnings(loo(ll, r_eff = r_eff)),
       waic = suppressWarnings(waic(ll)))
}

compute_metrics <- function(fit, ic) {
  mat <- as.matrix(fit$samples)
  mean_pars <- setdiff(fit$params, "r")
  P  <- matrix(colMeans(mat[, mean_pars, drop = FALSE]), nrow = 1, dimnames = list(NULL, mean_pars))
  mu <- drop(compute_mu(fit$form, fit$x, P))

  ll_bic <- if (fit$family == "pois") sum(dpois(fit$y, mu, log = TRUE)) else
    sum(dnbinom(fit$y, size = mean(mat[, "r"]), mu = mu, log = TRUE))

  rhat <- tryCatch(max(gelman.diag(fit$samples[, fit$params], multivariate = FALSE,
                                   autoburnin = FALSE)$psrf[, 1]),
                   error = function(e) NA_real_)

  tibble(form = fit$form, family = fit$family,
         RMSE    = sqrt(mean((fit$y - mu)^2)),
         WAIC    = ic$waic$estimates["waic", "Estimate"],
         p_WAIC  = ic$waic$estimates["p_waic", "Estimate"],
         LOOIC   = ic$loo$estimates["looic", "Estimate"],
         BIC     = -2 * ll_bic + length(fit$params) * log(length(fit$y)),
         n_pareto_k_gt_0.7 = sum(ic$loo$diagnostics$pareto_k > 0.7),
         max_Rhat = rhat)
}

# Signed ELPD difference between two models (positive = model A predicts better), with SE
elpd_diff <- function(loo_a, loo_b) {
  d <- loo_a$pointwise[, "elpd_loo"] - loo_b$pointwise[, "elpd_loo"]
  c(elpd_diff = sum(d), se_diff = sqrt(length(d) * var(d)))
}

## =============================================================================
## 4. Fit every model for one DEG-count dataset
## =============================================================================
run_model_set <- function(deg_counts, set_name, mcmc) {
  fits <- list(); loos <- list(); metrics <- list()
  for (dir in directions) {
    d <- deg_counts %>% filter(direction == dir)
    for (form in forms) for (fam in families) {
      name <- paste(run_tag, set_name, dir, form, fam, sep = "_")
      message("Fitting or loading ", name)
      fit <- tryCatch(fit_or_load(name, d$count, d$mean_distance, form, fam, mcmc),
                      error = function(e) { message("  FAILED: ", conditionMessage(e)); NULL })
      if (is.null(fit)) next
      key <- paste(dir, form, fam, sep = "_")
      ic  <- get_loo(fit)
      fits[[key]] <- fit
      loos[[key]] <- ic$loo
      metrics[[key]] <- compute_metrics(fit, ic) %>% mutate(direction = dir, .before = 1)
    }
  }
  metrics <- bind_rows(metrics)

  # ELPD of each model relative to the best model in the same direction and family
  metrics <- metrics %>%
    group_by(direction, family) %>%
    mutate(best = form[which.min(LOOIC)]) %>%
    ungroup() %>%
    mutate(cmp = pmap(list(direction, form, family, best), function(dir, f, fam, b) {
      if (f == b) return(c(elpd_diff = 0, se_diff = 0))
      elpd_diff(loos[[paste(dir, f, fam, sep = "_")]], loos[[paste(dir, b, fam, sep = "_")]])
    }),
    elpd_diff_vs_best = map_dbl(cmp, "elpd_diff"),
    se_diff_vs_best   = map_dbl(cmp, "se_diff")) %>%
    select(-cmp, -best) %>%
    arrange(direction, family, LOOIC)

  list(fits = fits, loos = loos, metrics = metrics)
}

# Chosen model vs. linear and vs. no distance effect, per direction
chosen_contrasts <- function(set) {
  map_dfr(directions, function(dir) {
    k <- function(f) paste(dir, f, CHOSEN_FAMILY, sep = "_")
    if (!all(c(k(CHOSEN_FORM), k("linear"), k("constant")) %in% names(set$loos))) return(NULL)
    vs_lin  <- elpd_diff(set$loos[[k(CHOSEN_FORM)]], set$loos[[k("linear")]])
    vs_null <- elpd_diff(set$loos[[k(CHOSEN_FORM)]], set$loos[[k("constant")]])
    tibble(direction = dir,
           elpd_vs_linear = vs_lin[1],   se_vs_linear = vs_lin[2],
           elpd_vs_null   = vs_null[1],  se_vs_null   = vs_null[2])
  })
}

## =============================================================================
## 5. Main analysis (Table S2)
## =============================================================================
deg_counts <- build_deg_counts(res_list, dist_map, MAIN_PADJ, MAIN_LFC, EXCLUDE_CONSPECIFIC)
print(deg_counts)

main <- run_model_set(deg_counts, "main", MAIN_MCMC)
print(main$metrics, n = Inf)
write.csv(main$metrics, out("tableS2_model_comparison.csv"), row.names = FALSE)

main_contrasts <- chosen_contrasts(main)
print(main_contrasts)
write.csv(main_contrasts, out("chosen_model_contrasts.csv"), row.names = FALSE)

if (any(main$metrics$max_Rhat > 1.05, na.rm = TRUE))
  warning("Some models have Rhat > 1.05; increase n.iter in MAIN_MCMC and set REFIT <- TRUE")

## =============================================================================
## 6. Figures for the chosen model
## =============================================================================
posterior_predictive <- function(fit, xvals, n_draws = 4000) {
  mat <- as.matrix(fit$samples)
  mat <- mat[round(seq(1, nrow(mat), length.out = min(n_draws, nrow(mat)))), , drop = FALSE]
  MU  <- pmax(compute_mu(fit$form, xvals, mat), 1e-8)
  Y   <- if (fit$family == "pois") rpois(length(MU), MU) else
    rnbinom(length(MU), size = rep(mat[, "r"], times = ncol(MU)), mu = MU)
  Y <- matrix(Y, nrow = nrow(MU))
  tibble(x = xvals, mean = colMeans(Y),
         lower = apply(Y, 2, quantile, 0.025), upper = apply(Y, 2, quantile, 0.975))
}

x_new <- seq(min(deg_counts$mean_distance), max(deg_counts$mean_distance), length.out = 200)
pp <- map_dfr(directions, function(dir) {
  posterior_predictive(main$fits[[paste(dir, CHOSEN_FORM, CHOSEN_FAMILY, sep = "_")]], x_new) %>%
    mutate(direction = dir)
})

dir_cols <- c(up = "blue", down = "red", total = "black")
p_fit <- ggplot() +
  geom_ribbon(data = pp, aes(x, ymin = lower, ymax = upper, fill = direction), alpha = 0.2) +
  geom_line(data = pp, aes(x, mean, colour = direction), linewidth = 1.2) +
  geom_point(data = deg_counts, aes(mean_distance, count, colour = direction), size = 2) +
  scale_colour_manual(values = dir_cols) + scale_fill_manual(values = dir_cols) +
  labs(x = paste("Genetic distance to maternal species (", MATERNAL, ")"), y = "DEG count",
       title = paste("Negative binomial", CHOSEN_FORM, "model by direction")) +
  theme_minimal()
save_svg(p_fit, paste0(run_tag, "_deg_", CHOSEN_FORM, "_", CHOSEN_FAMILY, "_fit.svg"))

if (CHOSEN_FORM %in% c("power", "exp", "linear")) {
  b_draws <- map_dfr(directions, function(dir) {
    fit <- main$fits[[paste(dir, CHOSEN_FORM, CHOSEN_FAMILY, sep = "_")]]
    tibble(direction = dir, b = as.matrix(fit$samples)[, "b"])
  })
  p_b <- ggplot(b_draws, aes(b, colour = direction, fill = direction)) +
    geom_density(alpha = 0.3) +
    scale_colour_manual(values = dir_cols) + scale_fill_manual(values = dir_cols) +
    labs(title = "Posterior distribution of b", x = "b", y = "Density") +
    theme_minimal()
  save_svg(p_b, paste0(run_tag, "_posterior_b.svg"), width = 6, height = 4)
  print(b_draws %>% group_by(direction) %>%
          summarise(median = median(b), lower = quantile(b, 0.025), upper = quantile(b, 0.975)))
}

## =============================================================================
## 7. Threshold sensitivity grid (Table S3)
## =============================================================================
if (RUN_GRID) {
  grid <- expand.grid(padj_cut = GRID_PADJ, lfc_cut = GRID_LFC)

  grid_sets <- pmap(grid, function(padj_cut, lfc_cut) {
    set_name <- paste0("p", padj_cut, "_lfc", lfc_cut)
    message("=== Threshold ", set_name, " ===")
    dc <- build_deg_counts(res_list, dist_map, padj_cut, lfc_cut, EXCLUDE_CONSPECIFIC)
    s  <- run_model_set(dc, set_name, GRID_MCMC)
    list(metrics   = s$metrics %>% mutate(padj_cut = padj_cut, lfc_cut = lfc_cut, .before = 1),
         contrasts = chosen_contrasts(s) %>% mutate(padj_cut = padj_cut, lfc_cut = lfc_cut, .before = 1))
  })

  tableS3 <- map_dfr(grid_sets, "metrics") %>% arrange(direction, padj_cut, lfc_cut, family, LOOIC)
  write.csv(tableS3, out("tableS3_threshold_sensitivity.csv"), row.names = FALSE)

  # Best model by LOOIC within each threshold x direction (negative binomial only)
  winners <- tableS3 %>%
    filter(family == "negbin") %>%
    group_by(padj_cut, lfc_cut, direction) %>%
    slice_min(LOOIC, n = 1, with_ties = FALSE) %>%
    ungroup()
  form_stability <- winners %>% dplyr::count(direction, form, name = "n_thresholds") %>%
    arrange(direction, desc(n_thresholds))
  print(form_stability)
  write.csv(form_stability, out("tableS3_form_stability.csv"), row.names = FALSE)

  # Chosen model vs. linear and vs. no distance effect at every threshold
  grid_contrasts <- map_dfr(grid_sets, "contrasts")
  print(grid_contrasts, n = Inf)
  write.csv(grid_contrasts, out("tableS3_chosen_model_contrasts.csv"), row.names = FALSE)
}
