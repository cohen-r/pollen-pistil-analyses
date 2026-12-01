############################################################
# scripts/ptgr/01_clean_ptgr.R
# Builds the cleaned pollen tube growth rate (PTGR) table from the raw
# field and microscopy files. One row per pistil; the blind-scoring
# alphanumeric codes are used only to join the raw files and are dropped.
#
#   Rscript scripts/ptgr/01_clean_ptgr.R
#
# Input  (data/ptgr/raw/): Field_Data.csv, PT_growth.csv, PT_Measurements.csv,
#                          Alphanumeric_Key.csv, Duplicated_samples.csv (optional)
# Output: data/ptgr/ptgr_clean.csv  (column descriptions in README.md)
#
# Every pistil is kept. Rows that the analysis excludes are flagged
# (image_excluded, contaminated_individual) rather than removed, so the
# exclusions are visible in the shared data.
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

RAW_DIR  <- "data/ptgr/raw"
OUT_FILE <- "data/ptgr/ptgr_clean.csv"

## ---- Contamination rule for no-pollen controls ----------------------------------
# An individual is flagged when any of its no-pollen control pistils shows
# pollen tubes. These two settings record judgment calls:
COUNT_STIGMA_ONLY_AS_CONTAM <- TRUE  # tube length > 0 but not past the stigma (e.g. PG I148)
KEEP_IDS <- character(0)             # individuals to keep despite the rule, e.g. "PG I101"

## ---- 1. Read raw files ----------------------------------------------------------
# Everything is read as text (numbers are converted below). quote = "" as in the
# original files: commas inside notes were written as "(comma)".
read_raw <- function(file) {
  read.table(file.path(RAW_DIR, file), header = TRUE, sep = ",", quote = "",
             colClasses = "character", na.strings = character(0), check.names = FALSE) %>%
    mutate(across(everything(), trimws))
}

field  <- read_raw("Field_Data.csv")
growth <- read_raw("PT_growth.csv")
meas   <- read_raw("PT_Measurements.csv")
key    <- read_raw("Alphanumeric_Key.csv")

normalize_cross <- function(x) gsub("\\s+", " ", trimws(x))

## ---- 2. Minutes since pollination for each T1/T2 collection ---------------------
to_time <- function(date, clock) as.POSIXct(paste(date, clock), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")

times <- field %>%
  mutate(cross = normalize_cross(cross),
         pollinated = to_time(date, time_pollinated),
         T1 = as.numeric(difftime(to_time(date, t1), pollinated, units = "mins")),
         T2 = as.numeric(difftime(to_time(date, t2), pollinated, units = "mins"))) %>%
  select(cross, individual_id, T1, T2) %>%
  pivot_longer(c(T1, T2), names_to = "time", values_to = "minutes_since_pollination")

dup_times <- times %>% count(cross, individual_id, time) %>% filter(n > 1)
if (nrow(dup_times) > 0) {
  warning(nrow(dup_times), " cross/individual/timepoint combinations appear more than once in ",
          "Field_Data.csv; their pistils will be duplicated in the join. Check:")
  print(dup_times)
}

## ---- 3. Join growth scoring, measurements, and the sample key --------------------
pt <- growth %>%
  inner_join(meas, by = "alphanumeral", suffix = c("_g", "_m")) %>%
  inner_join(key,  by = "alphanumeral") %>%
  mutate(cross = normalize_cross(cross)) %>%
  left_join(times, by = c("cross", "individual_id", "time"))

cat("Pistils after joining raw files:", nrow(pt), "\n")

## ---- 4. Derived columns ---------------------------------------------------------------
yn <- function(x) {
  x <- tolower(x)
  case_when(x == "y" ~ TRUE, x %in% c("n", "") ~ FALSE, TRUE ~ NA)
}
to_num <- function(x) suppressWarnings(as.numeric(gsub(",", "", x)))

pt <- pt %>%
  mutate(
    left  = trimws(sub("\\s*X.*", "", cross)),
    right = trimws(sub(".*X\\s*", "", cross)),
    # pollen donor x maternal species; no-pollen controls are written both ways (NP X PG, PG X NP)
    pollen_donor     = ifelse(right == "NP", "NP", left),
    maternal_species = ifelse(right == "NP", left, right),
    cross_type = case_when(pollen_donor == "NP"               ~ "no-pollen control",
                           pollen_donor == maternal_species   ~ "conspecific",
                           TRUE                               ~ "heterospecific"),
    across(c(pollen_grains, pt_stigma, q1, q2, q3, q4, at_end), yn),
    farthest_quarter = case_when(q4 ~ 4L, q3 ~ 3L, q2 ~ 2L, q1 ~ 1L,
                                 !q1 & !q2 & !q3 & !q4 ~ 0L, TRUE ~ NA_integer_),
    across(c(style_length, stigma_depth, pt_length), to_num),
    image_exclusion_note = case_when(exclude_g != "" & exclude_m != "" ~ paste(exclude_g, exclude_m, sep = "; "),
                                     exclude_g != "" ~ exclude_g,
                                     exclude_m != "" ~ exclude_m,
                                     TRUE ~ ""),
    image_excluded       = image_exclusion_note != "",
    # PTGR = tube length / time since pollination (T1 and T2 treated independently)
    ptgr = ifelse(!at_end & pt_length > 0 & minutes_since_pollination > 0,
                  pt_length / minutes_since_pollination, NA_real_),
    # Tubes at the base of the style: true rate is at least style length / time
    ptgr_lower_bound = ifelse(at_end & minutes_since_pollination > 0,
                              style_length / minutes_since_pollination, NA_real_)
  )

unclear_end <- pt %>% filter(is.na(at_end))
if (nrow(unclear_end) > 0)
  warning(nrow(unclear_end), " pistils have an unclear 'reached base' value (not y/n); kept as NA")

## ---- 5. Flags -----------------------------------------------------------------------------
contam_ids <- pt %>%
  filter(cross_type == "no-pollen control", !image_excluded) %>%
  filter(at_end %in% TRUE | farthest_quarter > 0 |
           (COUNT_STIGMA_ONLY_AS_CONTAM & pt_length > 0)) %>%
  distinct(individual_id) %>%
  pull(individual_id) %>%
  setdiff(KEEP_IDS)

pt <- pt %>% mutate(contaminated_individual = individual_id %in% contam_ids)

dup_file <- file.path(RAW_DIR, "Duplicated_samples.csv")
if (file.exists(dup_file)) {
  dups <- read_raw("Duplicated_samples.csv") %>%
    mutate(cross = normalize_cross(cross)) %>%
    distinct(cross, cross2, individual_id) %>%
    mutate(possible_duplicate = TRUE)
  pt <- pt %>%
    left_join(dups, by = c("cross", "cross2", "individual_id")) %>%
    mutate(possible_duplicate = coalesce(possible_duplicate, FALSE))
} else {
  pt$possible_duplicate <- NA
}

## ---- 6. Final table ------------------------------------------------------------------------
ptgr_clean <- pt %>%
  transmute(
    cross, cross_type, pollen_donor, maternal_species, individual_id,
    timepoint = time, field_date = date, minutes_since_pollination,
    pollen_on_stigma = pollen_grains, tubes_in_stigma = pt_stigma,
    tubes_q1 = q1, tubes_q2 = q2, tubes_q3 = q3, tubes_q4 = q4,
    reached_base = at_end, farthest_quarter,
    style_length, stigma_depth, pt_length,
    ptgr = round(ptgr, 4), ptgr_lower_bound = round(ptgr_lower_bound, 4),
    image_excluded, image_exclusion_note, contaminated_individual, possible_duplicate,
    cross2, collector, measurer,
    notes_field = notes, notes_growth = notes_g, notes_measurement = notes_m
  ) %>%
  arrange(maternal_species, cross, individual_id, timepoint)

write.csv(ptgr_clean, OUT_FILE, row.names = FALSE, na = "")

cat("\nWrote", nrow(ptgr_clean), "pistils to", OUT_FILE, "\n")
cat("Image-excluded pistils:", sum(ptgr_clean$image_excluded), "\n")
cat("Contaminated individuals:", length(contam_ids), "\n")
print(ptgr_clean %>%
        filter(!image_excluded, !contaminated_individual) %>%
        count(cross, cross_type, name = "pistils_retained"))
