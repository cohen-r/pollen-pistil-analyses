############################################################
# scripts/ptgr/02_ptgr_analysis.R
# Pollen tube growth rate (PTGR) analyses from data/ptgr/ptgr_clean.csv
#
#   Rscript scripts/ptgr/02_ptgr_analysis.R
#
#  - main analysis: Gamma GLMM of PTGR ~ phylogenetic distance in
#    P. groenlandica pistils, maternal individual as random intercept
#  - distance classes: likelihood ratio test + Tukey-adjusted comparisons
#  - donor comparisons: donor x donor vs. donor x PG (Gamma GLMMs)
#  - tubes that reached the base of the style: right-censored
#    (censored-normal GLMMs on log PTGR)
# Outputs go to results/ptgr/.
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(glmmTMB)       # Gamma GLMMs
  library(GLMMadaptive)  # censored mixed models
  library(emmeans)
})

OUT_DIR <- "results/ptgr"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
donors <- c("CM", "CS", "MG", "PP", "PB")   # donor species with conspecific crosses

## ---- 1. Data: drop image-excluded pistils and contaminated individuals ---------------
ptgr <- read.csv("data/ptgr/ptgr_clean.csv", stringsAsFactors = FALSE)

n_contam_ind     <- n_distinct(ptgr$individual_id[ptgr$contaminated_individual & !ptgr$image_excluded])
n_contam_pistils <- sum(ptgr$contaminated_individual & !ptgr$image_excluded &
                          ptgr$timepoint %in% c("T1", "T2"))

dat <- ptgr %>%
  filter(!image_excluded, !contaminated_individual, !is.na(reached_base),
         timepoint %in% c("T1", "T2"))

# Phylogenetic distance of each pollen donor to P. groenlandica (same file as the RNA-seq analyses)
donor_tips <- c(PG = "Pedicularisgroenlandica", PB = "Pedicularisbracteosa", PP = "Pedicularisprocera",
                CM = "Castillejaminiata", CS = "Castillejasulphurea", MG = "Mimulusguttatus")
distances <- read.csv("data/phylogeny/genetic_distance_to_pg.csv") %>%
  transmute(tip = gsub(" ", "", tip), mean_distance) %>%
  bind_rows(tibble(tip = "Pedicularisgroenlandica", mean_distance = 0)) %>%
  inner_join(tibble(pollen_donor = names(donor_tips), tip = donor_tips), by = "tip") %>%
  transmute(pollen_donor, maternal_species = "PG", mean_distance)
print(distances)

## ---- 2. P. groenlandica analysis dataset ------------------------------------------------
pg_all <- dat %>%
  filter(maternal_species == "PG", pollen_donor != "NP") %>%
  left_join(distances, by = c("pollen_donor", "maternal_species")) %>%
  mutate(fate = case_when(
    is.na(mean_distance)                                         ~ "dropped: no distance for donor",
    is.na(minutes_since_pollination) | minutes_since_pollination <= 0 ~ "dropped: no time since pollination",
    is.na(style_length) | is.na(stigma_depth)                    ~ "dropped: missing style/stigma",
    reached_base                                                 ~ "included: censored (reached base)",
    is.na(pt_length) | pt_length == 0                            ~ "dropped: no pollen tube",
    TRUE                                                         ~ "included: observed rate"))
cat("\nFate of every P. groenlandica T1/T2 pistil:\n")
print(count(pg_all, fate))

pg <- pg_all %>%
  filter(grepl("^included", fate)) %>%
  mutate(
    rate           = ifelse(reached_base, ptgr_lower_bound, ptgr),
    event          = as.integer(!reached_base),   # 0 = right-censored
    cross_type     = factor(cross_type, levels = c("conspecific", "heterospecific")),
    individual_id  = factor(individual_id),
    style_z        = as.numeric(scale(style_length)),   # standardized so the models converge
    stigma_z       = as.numeric(scale(stigma_depth)),
    y_cens         = cbind(log(rate), ifelse(event == 1, 0, 2)),  # 0 = observed, 2 = right-censored
    distance_class = factor(round(mean_distance))
  )
pg_obs <- filter(pg, event == 1)

table_counts <- pg %>%
  group_by(cross, mean_distance) %>%
  summarise(pistils = n(), individuals = n_distinct(individual_id),
            observed = sum(event == 1), censored = sum(event == 0), .groups = "drop") %>%
  arrange(mean_distance)
print(table_counts)
write.csv(table_counts, file.path(OUT_DIR, "tableS6_pg_counts.csv"), row.names = FALSE)

get_coef <- function(m, term) {
  tab <- if (inherits(m, "glmmTMB")) coef(summary(m))$cond
         else if (inherits(m, "MixMod")) summary(m)$coef_table
         else coef(summary(m))
  c(estimate = tab[term, 1], se = tab[term, 2], p = tab[term, ncol(tab)])
}

## ---- 3. Main analysis -------------------------------------------------------------------
m_main <- glmmTMB(rate ~ mean_distance + style_z + stigma_z + (1 | individual_id),
                  family = Gamma(link = "log"), data = pg_obs)
print(summary(m_main))
m_main_glm <- glm(rate ~ mean_distance + style_z + stigma_z,
                  family = Gamma(link = "log"), data = pg_obs)

m_bin  <- glmmTMB(rate ~ distance_class + style_z + stigma_z + (1 | individual_id),
                  family = Gamma(link = "log"), data = pg_obs)
m_bin0 <- update(m_bin, . ~ . - distance_class)
lrt_bin <- anova(m_bin0, m_bin)
print(lrt_bin)

emm_bin   <- emmeans(m_bin, ~ distance_class, type = "response")
pairs_bin <- as.data.frame(pairs(emm_bin, adjust = "tukey"))
print(pairs_bin)
write.csv(pairs_bin, file.path(OUT_DIR, "distance_class_pairwise_tukey.csv"), row.names = FALSE)

## ---- 4. Donor comparisons: donor x donor vs. donor x PG ------------------------------
dc_all <- dat %>%
  filter(pollen_donor %in% donors,
         maternal_species == "PG" | maternal_species == pollen_donor,
         !is.na(minutes_since_pollination), minutes_since_pollination > 0) %>%
  mutate(pistil_group = factor(ifelse(maternal_species == "PG", "PG pistil", "conspecific"),
                               levels = c("conspecific", "PG pistil")))

dc_end_counts <- dc_all %>%
  group_by(pollen_donor, pistil_group) %>%
  summarise(pistils = n(), n_reached_base = sum(reached_base),
            prop_reached_base = mean(reached_base), .groups = "drop")
write.csv(dc_end_counts, file.path(OUT_DIR, "donor_reached_base_counts.csv"), row.names = FALSE)

dc_obs <- dc_all %>%
  filter(!reached_base, !is.na(ptgr)) %>%
  mutate(rate = ptgr, individual_id = factor(individual_id))

fit_donor <- function(d) {
  m <- tryCatch(glmmTMB(rate ~ pistil_group + (1 | individual_id),
                        family = Gamma(link = "log"), data = d),
                error = function(e) NULL)
  cf <- if (is.null(m)) c(estimate = NA, se = NA, p = NA) else get_coef(m, "pistil_groupPG pistil")
  data.frame(
    n_con      = sum(d$pistil_group == "conspecific"),
    n_pg       = sum(d$pistil_group == "PG pistil"),
    mean_con   = mean(d$rate[d$pistil_group == "conspecific"]),
    mean_pg    = mean(d$rate[d$pistil_group == "PG pistil"]),
    glmm_ratio = unname(exp(cf["estimate"])),     # PG-pistil PTGR / conspecific PTGR
    glmm_p     = unname(cf["p"]),
    welch_p    = tryCatch(t.test(rate ~ pistil_group, data = d)$p.value,
                          error = function(e) NA_real_))
}
donor_results <- dc_obs %>%
  group_by(pollen_donor) %>%
  group_modify(~ fit_donor(.x)) %>%
  ungroup()
print(donor_results)
write.csv(donor_results, file.path(OUT_DIR, "donor_comparisons.csv"), row.names = FALSE)

## ---- 5. Tubes that reached the base of the style (censored analyses) ------------------
end_counts <- pg %>%
  group_by(cross_type) %>%
  summarise(pistils = n(), n_reached_base = sum(reached_base),
            prop_reached_base = mean(reached_base), .groups = "drop")
print(end_counts)

ft <- fisher.test(table(pg$cross_type, factor(pg$reached_base, levels = c(TRUE, FALSE))))

# Same comparison with the maternal individual as the unit (did any pistil reach the base?)
ind_end <- pg %>%
  group_by(individual_id, cross_type) %>%
  summarise(any_base = any(reached_base), .groups = "drop")
ft_ind <- fisher.test(table(ind_end$cross_type, factor(ind_end$any_base, levels = c(TRUE, FALSE))))

cens_model <- function(rhs, data)
  mixed_model(fixed = as.formula(paste("y_cens ~", rhs)), random = ~ 1 | individual_id,
              data = data, family = censored.normal())

m_excl      <- cens_model("mean_distance + style_z + stigma_z", pg_obs)
m_cens      <- cens_model("mean_distance + style_z + stigma_z", pg)
m_type_excl <- cens_model("cross_type + style_z + stigma_z", pg_obs)
m_type_cens <- cens_model("cross_type + style_z + stigma_z", pg)

slope_results <- rbind(
  "Gamma GLMM, observed only (main text)" = get_coef(m_main, "mean_distance"),
  "Censored GLMM, reached-base excluded"  = get_coef(m_excl, "mean_distance"),
  "Censored GLMM, reached-base censored"  = get_coef(m_cens, "mean_distance"))
type_results <- rbind(
  "Censored GLMM, reached-base excluded" = get_coef(m_type_excl, "cross_typeheterospecific"),
  "Censored GLMM, reached-base censored" = get_coef(m_type_cens, "cross_typeheterospecific"))
type_results <- cbind(type_results, rate_ratio = exp(type_results[, "estimate"]))
print(signif(slope_results, 4)); print(signif(type_results, 4))
write.csv(slope_results, file.path(OUT_DIR, "censored_distance_models.csv"))
write.csv(type_results,  file.path(OUT_DIR, "censored_contype_models.csv"))

## ---- 6. Figures ---------------------------------------------------------------------------
pred_grid <- data.frame(
  mean_distance = seq(min(pg$mean_distance), max(pg$mean_distance), length.out = 100),
  style_z = 0, stigma_z = 0, individual_id = NA)

pr <- predict(m_main, newdata = pred_grid, type = "link", se.fit = TRUE, re.form = NA)
pm <- pred_grid %>% mutate(fit = exp(pr$fit), lwr = exp(pr$fit - 1.96 * pr$se.fit),
                           upr = exp(pr$fit + 1.96 * pr$se.fit))
p_main <- ggplot(pg_obs, aes(mean_distance, rate)) +
  geom_boxplot(aes(group = distance_class), outlier.shape = NA, alpha = 0.3) +
  geom_jitter(width = 0.5, height = 0, alpha = 0.4) +
  geom_ribbon(data = pm, aes(x = mean_distance, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = "blue", alpha = 0.2) +
  geom_line(data = pm, aes(x = mean_distance, y = fit),
            inherit.aes = FALSE, colour = "blue", linewidth = 1.2) +
  labs(x = "Phylogenetic distance to P. groenlandica", y = "PTGR") +
  theme_classic()
ggsave(file.path(OUT_DIR, "fig_ptgr_glmm.svg"), p_main, width = 8, height = 6)

X   <- model.matrix(~ mean_distance + style_z + stigma_z, pred_grid)
eta <- drop(X %*% fixef(m_cens))
se  <- sqrt(rowSums((X %*% vcov(m_cens, parm = "fixed-effects")) * X))
pc  <- pred_grid %>% mutate(fit = exp(eta), lwr = exp(eta - 1.96 * se), upr = exp(eta + 1.96 * se))
p_cens <- ggplot(pg, aes(mean_distance, rate)) +
  geom_jitter(aes(shape = reached_base, colour = reached_base),
              width = 0.5, height = 0, alpha = 0.6, size = 2) +
  geom_ribbon(data = pc, aes(x = mean_distance, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = "blue", alpha = 0.2) +
  geom_line(data = pc, aes(x = mean_distance, y = fit),
            inherit.aes = FALSE, colour = "blue", linewidth = 1.2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2),
                     labels = c("Observed", "Reached base of style (lower bound)"), name = NULL) +
  scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "firebrick"),
                      labels = c("Observed", "Reached base of style (lower bound)"), name = NULL) +
  labs(x = "Phylogenetic distance to P. groenlandica", y = "PTGR") +
  theme_classic() + theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "figS_ptgr_censored.svg"), p_cens, width = 8, height = 6)

donor_lab <- donor_results %>%
  mutate(label = case_when(glmm_p < 0.001 ~ "***", glmm_p < 0.01 ~ "**",
                           glmm_p < 0.05 ~ "*", TRUE ~ ""))
p_donor <- ggplot(dc_obs, aes(pistil_group, rate, fill = pistil_group)) +
  geom_boxplot(alpha = 0.4, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  geom_text(data = donor_lab, aes(x = 1.5, label = label),
            y = max(dc_obs$rate) * 1.05, inherit.aes = FALSE, size = 8, fontface = "bold") +
  facet_wrap(~ pollen_donor) +
  scale_fill_manual(values = c("PG pistil" = "skyblue", "conspecific" = "salmon")) +
  labs(x = NULL, y = "PTGR") +
  theme_classic() + theme(legend.position = "none")
ggsave(file.path(OUT_DIR, "fig_donor_comparisons.svg"), p_donor, width = 8, height = 6)

## ---- 7. Numbers for the methods and results ----------------------------------------------
fp  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p)))
f4  <- function(x) sprintf("%.4f", x)
con <- end_counts %>% filter(cross_type == "conspecific")
het <- end_counts %>% filter(cross_type == "heterospecific")
glm_slope <- get_coef(m_main_glm, "mean_distance")

summary_text <- c(
  "=== METHODS ===",
  sprintf("Individuals with pollen tubes recorded in no-pollen controls were removed (%d pistils, %d individuals).",
          n_contam_pistils, n_contam_ind),
  sprintf("P. groenlandica analysis dataset: %d pistils from %d individuals (%d with observed PTGR, %d in which pollen tubes had reached the base of the style).",
          nrow(pg), n_distinct(pg$individual_id), nrow(pg_obs), sum(pg$event == 0)),
  "",
  "=== MAIN RESULTS (observed rates) ===",
  sprintf("Gamma GLMM, phylogenetic distance: beta = %s, SE = %s, P %s.",
          f4(slope_results[1, "estimate"]), f4(slope_results[1, "se"]), fp(slope_results[1, "p"])),
  sprintf("Same model without the random effect: beta = %s, P %s.", f4(glm_slope["estimate"]), fp(glm_slope["p"])),
  sprintf("Distance class LRT: chi-sq = %.2f, df = %d, P %s.",
          lrt_bin$Chisq[2], lrt_bin$`Chi Df`[2], fp(lrt_bin$`Pr(>Chisq)`[2])),
  "",
  "=== TUBES THAT REACHED THE BASE OF THE STYLE ===",
  sprintf("Reached the base in %d of %d conspecific pistils (%.1f%%) vs. %d of %d heterospecific pistils (%.1f%%) (Fisher's exact test, OR = %.2f, P %s; maternal individual as unit, OR = %.2f, P %s).",
          con$n_reached_base, con$pistils, 100 * con$prop_reached_base,
          het$n_reached_base, het$pistils, 100 * het$prop_reached_base,
          ft$estimate, fp(ft$p.value), ft_ind$estimate, fp(ft_ind$p.value)),
  sprintf("Phylogenetic distance on log(PTGR): beta = %s (P %s) excluded vs. %s (P %s) censored.",
          f4(slope_results[2, "estimate"]), fp(slope_results[2, "p"]),
          f4(slope_results[3, "estimate"]), fp(slope_results[3, "p"])),
  sprintf("Heterospecific PTGR as a proportion of conspecific: %.2f excluded vs. %.2f censored (P %s).",
          type_results[1, "rate_ratio"], type_results[2, "rate_ratio"], fp(type_results[2, "p"]))
)
writeLines(summary_text, file.path(OUT_DIR, "ptgr_numbers.txt"))
cat("\n", paste(summary_text, collapse = "\n"), "\n")
