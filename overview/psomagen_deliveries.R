# =============================================================================
# Overview: new Psomagen deliveries
# Author: GP2 Subtypes and Mechanisms - M.P.
# Date: Dec 10, 2026
# Description: Quick look at Psomagen deliveries not yet in the pipeline
#              (OVERVIEW_NEW_DELIVERIES), to decide what to add to DATASETS
#              (config.R): reads each delivery's QC table
#              (<DIR_DELIVERY>/<ID>/<ID>_QC_table.csv), links the samples to
#              the GP2 master key by GP2ID, as qc/1_build_sample_sheet_psomagen.R
#              does, and counts them per delivery by phenotype, genetic
#              ancestry (GP2_ANCESTRY_COL and the WGS label), cohort (study),
#              WGS availability, sex and array. The QC table doesn't give the
#              array, so it is detected from one idat per chip, as qc/1 does
#              (detect_chip_arrays). Also counts samples in more than one
#              delivery or already in the Psomagen sample sheet. Not part of
#              `make`. Saves OVERVIEW_DELIVERY_COUNTS (counts only)
# Usage:       Rscript overview/psomagen_deliveries.R
# =============================================================================

# --- 0. Setup ----------------------------------------------------------------

library(tidyverse)

# The deliveries are Psomagen's (DIR_DELIVERY, set for this data source)
DATA_SOURCE <- "psomagen"
source("config.R")
source("overview/config.R")
source("R/array_profiles.R")
source("R/idat_qc.R")

dir.create(DIR_OVERVIEW, showWarnings = FALSE, recursive = TRUE)

# --- 1. QC tables of the deliveries ------------------------------------------

read_delivery <- function(dataset) {
  f <- file.path(DIR_DELIVERY, dataset, paste0(dataset, "_QC_table.csv"))
  if (!file.exists(f)) {
    cat("  ", dataset, ": no QC table (", f, ")\n", sep = "")
    return(NULL)
  }
  read.csv(f, colClasses = "character") %>%
    transmute(Dataset = dataset, GP2ID = Sample_ID,
              Sentrix_ID = SentrixBarcode_A, Sentrix_Position = SentrixPosition_A,
              Basename = file.path(DIR_DELIVERY, dataset, Sentrix_ID,
                                   paste0(Sentrix_ID, "_", Sentrix_Position),
                                   paste0(Sentrix_ID, "_", Sentrix_Position)))
}

cat("Reading", length(OVERVIEW_NEW_DELIVERIES), "delivery QC tables from", DIR_DELIVERY, "\n")
samples <- map_dfr(OVERVIEW_NEW_DELIVERIES, read_delivery)
if (nrow(samples) == 0) {
  stop("No QC tables found - check that the Psomagen bucket is mounted at ", DIR_DELIVERY)
}
cat("Samples:", nrow(samples), "arrays,", n_distinct(samples$GP2ID), "distinct IDs\n")

# Array type: one green idat per chip (bead type count); no idats gives "No idats"
samples <- check_idats(samples, id_cols = c("Dataset", "GP2ID", "Sentrix_ID")) %>%
  detect_chip_arrays(chip_col = "Sentrix_ID") %>%
  mutate(Array = coalesce(Array, "No idats"))

# --- 2. GP2 master key -------------------------------------------------------

key_cols <- c("GP2ID", "study", "GP2_phenotype", "biological_sex_for_qc",
              GP2_ANCESTRY_COL, "wgs", "wgs_label")
master_key <- read.csv(GP2_MASTER_KEY, colClasses = "character")
missing_cols <- setdiff(key_cols, names(master_key))
if (length(missing_cols) > 0) {
  cat("Not in the master key (counted as unknown):", paste(missing_cols, collapse = ", "), "\n")
}
master_key <- master_key %>%
  select(any_of(key_cols)) %>%
  distinct(GP2ID, .keep_all = TRUE)

samples <- samples %>%
  left_join(master_key, by = "GP2ID") %>%
  mutate(in_master_key = GP2ID %in% master_key$GP2ID)
for (col in setdiff(key_cols, "GP2ID")) {
  if (!col %in% names(samples)) samples[[col]] <- NA_character_
}

# Counted per person: a sample delivered twice (e.g. a re-run) counts once
samples <- samples %>%
  mutate(phenotype = coalesce(na_if(GP2_phenotype, ""), "Unknown"),
         ancestry  = coalesce(na_if(.data[[GP2_ANCESTRY_COL]], ""), "Unknown"),
         ancestry_wgs = if_else(wgs %in% c("1", "1.0"), coalesce(na_if(wgs_label, ""), "Unknown"),
                                "No WGS"),
         study = coalesce(na_if(study, ""), "Unknown"),
         sex   = coalesce(na_if(biological_sex_for_qc, ""), "Unknown"))
unmatched <- samples %>% filter(!in_master_key)
cat("Not in the master key:", n_distinct(unmatched$GP2ID), "IDs",
    if (nrow(unmatched) > 0) paste0("(e.g. ", paste(head(unique(unmatched$GP2ID), 3), collapse = ", "), ")"),
    "\n")

# Samples in more than one new delivery, or already in the pipeline
dup_ids <- samples %>% count(GP2ID) %>% filter(n > 1) %>% pull(GP2ID)
existing <- if (file.exists(SAMPLE_SHEET)) read.csv(SAMPLE_SHEET, colClasses = "character")$GP2ID else character(0)
cat("IDs in more than one new delivery:", length(dup_ids), "\n")
cat("IDs already in the Psomagen sample sheet (", paste(DATASETS, collapse = ", "), "): ",
    sum(unique(samples$GP2ID) %in% existing), "\n", sep = "")

# --- 3. Counts ---------------------------------------------------------------

people <- samples %>% distinct(GP2ID, .keep_all = TRUE)

show <- function(title, d) {
  cat("\n", title, "\n", sep = "")
  print(as.data.frame.matrix(d), right = TRUE)
}
show("Arrays per delivery and array type (chips are read, not the QC table):",
     table(samples$Dataset, samples$Array))
show("Arrays per delivery and phenotype:", table(samples$Dataset, samples$phenotype))
show(paste0("People by phenotype and ancestry (", GP2_ANCESTRY_COL, "):"),
     table(people$ancestry, people$phenotype))
show("People by phenotype and WGS ancestry (wgs_label; No WGS = not sequenced):",
     table(people$ancestry_wgs, people$phenotype))
show("People by cohort (study) and phenotype:", table(people$study, people$phenotype))
show("People by delivery and ancestry:", table(samples$Dataset, samples$ancestry))

# Long table: delivery (or All) x variable x level, people counted once per
# delivery and once overall
count_long <- function(d, dataset) {
  map_dfr(c("phenotype", "ancestry", "ancestry_wgs", "study", "sex", "Array"), function(v) {
    d %>% count(phenotype_group = phenotype, level = .data[[v]], name = "n") %>%
      mutate(variable = v)
  }) %>%
    mutate(dataset = dataset, .before = 1)
}
counts <- bind_rows(
  map_dfr(unique(samples$Dataset), function(ds) {
    count_long(samples %>% filter(Dataset == ds) %>% distinct(GP2ID, .keep_all = TRUE), ds)
  }),
  count_long(people, "All")) %>%
  select(dataset, variable, level, phenotype = phenotype_group, n)

# --- 4. Save -----------------------------------------------------------------

write.csv(counts, OVERVIEW_DELIVERY_COUNTS, row.names = FALSE)
cat("\nCounts saved to:", OVERVIEW_DELIVERY_COUNTS, "\n")
cat("Next: add the deliveries to analyze to DATASETS (config.R) and run make qc SOURCE=psomagen\n")
