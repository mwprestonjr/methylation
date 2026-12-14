# =============================================================================
# Quality Control
# Author: GP2 Subtypes and Mechanisms - M.E., M.P.
# Date: April 29, 2026
# Updated: Sept 29, 2026
# Description: Reads the idat files in the sample sheet (qc/1 scripts) into
#              minfi, runs QC following the minfi user guide, optionally
#              computes SeSAMe per-sample QC stats (USE_SESAME_QC), filters
#              failed samples and probes, normalizes using preprocessFunnorm,
#              and saves QC-passed data plus the data for the QC figures
#              (drawn by 3_qc_plots.R). Works for any array in
#              R/array_profiles.R; one array type per run
# Usage:       Rscript qc/2_qc.R <data source>   (see config.R)
# =============================================================================

# --- 0. Setup ----------------------------------------------------------------
library(minfi)
library(tidyverse)
library(maxprobes)

# Load shared configuration, array profiles and QC helpers
source("config.R")
source("qc/config.R")
source("R/array_profiles.R")
source("R/idat_qc.R")
source("R/density.R")
source("R/mvalues.R")

# --- 0. Load sample sheet ----------------------------------------------------

cat("Loading sample sheet...\n")
targets <- read.csv(SAMPLE_SHEET,
                    colClasses = c(Sentrix_ID = "character",
                                   Sentrix_Position = "character",
                                   clinical_id = "character",
                                   Basename = "character"))
# Quick checks
cat("Samples loaded:", nrow(targets), "\n")
cat("Samples per dataset and array:\n")
print(table(targets$Dataset, targets$Array))
cat("Phenotype breakdown:\n")
print(table(targets$phenotype, useNA = "ifany"))
cat("Female:", sum(targets$sex == "Female", na.rm = TRUE), "\n")
cat("Male:", sum(targets$sex == "Male", na.rm = TRUE), "\n")
cat("\nSex by phenotype breakdown:\n")
print(table(targets$phenotype, targets$sex))

# minfi can't read different array types into one RGChannelSet, and the
# annotation and cross-reactive probes depend on the array
array_type <- unique(targets$Array)
if (length(array_type) != 1 || !array_type %in% names(ARRAY_PROFILES)) {
  stop("Sample sheet must contain exactly one supported array type (",
       paste(names(ARRAY_PROFILES), collapse = ", "), "); found: ",
       paste(array_type, collapse = ", "), " - see the array table from the qc/1 sample sheet script")
}
profile <- ARRAY_PROFILES[[array_type]]
library(profile$anno_pkg, character.only = TRUE)
cat("Array:", array_type, "- annotation:", profile$anno_pkg, "\n")

# Checked now rather than at step 4, hours into the run
if (!DUPLICATE_METRIC %in% c("frac_dt_cg", "mean_detP")) {
  stop("DUPLICATE_METRIC (qc/config.R) must be \"frac_dt_cg\" or \"mean_detP\"")
}
if (DUPLICATE_METRIC == "frac_dt_cg" && !USE_SESAME_QC) {
  stop("DUPLICATE_METRIC = \"frac_dt_cg\" needs USE_SESAME_QC = TRUE (qc/config.R)")
}

# --- 1. SeSAMe QC stats ---------------------------------------------------

# Per-sample detection (pOOBAH), intensity, dye bias and beta distribution
# (sesame_qc_stats in R/idat_qc.R). Only runs when USE_SESAME_QC is TRUE
# (see qc/config.R), and then its detection rate is used for sample removal in 3d.
if (USE_SESAME_QC) {
  cat("\nComputing SeSAMe QC stats \n")
  sesame_qc <- bind_cols(
    targets %>% select(GP2ID, GP2sampleID, clinical_id, Dataset, Sentrix_ID, Sentrix_Position),
    sesame_qc_stats(targets$Basename)
  )
  write.csv(sesame_qc, file.path(DIR_RESULTS_QC, "qc_sesame_stats.csv"), row.names = FALSE)
  cat("SeSAMe QC stats saved\n")
} else {
  cat("\nSkipping SeSAMe QC (USE_SESAME_QC = FALSE); using minfi detection p-values\n")
}

# --- 2. Read IDAT files into minfi ------------------------------------------------------

cat("\nReading IDAT files into minfi...\n")
rgSet <- read.metharray.exp(targets = targets,
                        verbose   = TRUE,
                        force     = TRUE,
                        extended = TRUE)

# annotate the RGChannelSet with the array and annotation version from the
# profile (minfi's own guess is wrong for EPICv2)
annotation(rgSet) <- profile$annotation

# Verify metadata attached correctly
cat("RGChannelSet dimensions:", dim(rgSet), "\n")
cat("Array type:", annotation(rgSet)["array"], "\n")
cat("Sample metadata columns:", ncol(pData(rgSet)), "\n")
cat("First few GP2IDs:", head(pData(rgSet)$GP2ID), "\n")

# --- 3. Initial QC -----------------------------------------------------------

cat("\nRunning initial QC...\n")

# 3a. Median methylated vs unmethylated intensity per sample (plotted in qc/3_qc_plots.R)
mSet <- preprocessRaw(rgSet)
qc   <- getQC(mSet)

# 3b. Sex prediction: predicted vs reported sex (R12: "Female"/"Male";
# check_sex in R/idat_qc.R)
cat("\nPredicting sex from methylation data...\n")
sex_check <- bind_cols(targets %>% select(GP2ID, clinical_id, Dataset),
                       check_sex(mSet, targets$sex))

cat("Sex discordant samples:", sum(sex_check$sex_discordant, na.rm = TRUE), "\n")
if (sum(sex_check$sex_discordant, na.rm = TRUE) > 0) {
  cat("Discordant samples:\n")
  print(sex_check %>% filter(sex_discordant))
}

# 3c. Beta density curves BEFORE normalization, computed as in
# minfi::densityPlot. Saved so the density figures can be redrawn without the
# full beta matrices. Curves are per sample, so compute them for all samples
# now and keep the QC-passed ones later; mSet can then be freed before the
# detection p-values (density_curves in R/density.R)
density_before <- density_curves(getBeta(mSet))
sample_names   <- colnames(mSet)   # idat basename, matches the beta matrix columns

rm(mSet)
invisible(gc())

# 3d. Detection p-values
# Computed in sample chunks to limit peak memory (detectionP is per-sample)
cat("\nComputing detection p-values...\n")
chunks <- split(seq_len(ncol(rgSet)), ceiling(seq_len(ncol(rgSet)) / DETP_CHUNK_SIZE))
detP <- do.call(cbind, lapply(chunks, function(i) {
  cat("  samples", min(i), "-", max(i), "\n")
  detectionP(rgSet[, i])
}))

# compute fraction of failed probes per sample
failed <- detP > DETECTION_P_THRESHOLD
cat("Fraction of failed probes per sample:\n")
print(round(colMeans(failed), 4))
cat("Probes failed in >50% of samples:",
    sum(rowMeans(failed) > 0.5), "\n")

# Mean detection p-value per sample for plotting and sample-level QC
mean_detP <- colMeans(detP)
cat("Mean detection p-value range:",
    round(min(mean_detP), 6), "to", round(max(mean_detP), 6), "\n")

# Identify failed samples, using the method chosen by USE_SESAME_QC in qc/config.R
# (sesame_qc rows are in the same order as targets and the rgSet columns)
if (USE_SESAME_QC) {
  failed_samples <- sesame_qc$frac_dt_cg < SESAME_MIN_FRAC_DETECTED
  cat("Samples failing SeSAMe detection (fraction of cg probes detected <",
      SESAME_MIN_FRAC_DETECTED, "):", sum(failed_samples), "\n")
} else {
  failed_samples <- mean_detP > DETECTION_P_THRESHOLD
  cat("Samples failing minfi detection p-value threshold (mean p >",
      DETECTION_P_THRESHOLD, "):", sum(failed_samples), "\n")
}
if (sum(failed_samples) > 0) {
  cat("Failed samples:\n")
  print(targets[failed_samples, c("GP2ID", "clinical_id", "Dataset")])
}

# --- 4. Remove failed samples ------------------------------------------------

cat("\nRemoving failed samples...\n")
sex_discordant    <- sex_check$sex_discordant %in% TRUE
# Samples whose X/Y copy number can't be computed (check_sex) have broken
# intensities, so they are removed whatever REMOVE_SEX_DISCORDANT says
samples_to_remove <- failed_samples | sex_check$sex_check_failed |
                     (REMOVE_SEX_DISCORDANT & sex_discordant)
cat("Removing sex discordant samples:", REMOVE_SEX_DISCORDANT, "\n")
cat("Removing samples whose sex check failed:", sum(sex_check$sex_check_failed), "\n")

# 4a. Duplicate arrays of one person (GP2ID, or clinical_id without one)
# among the samples passing so far: keep the best by DUPLICATE_METRIC, or
# remove all if they fail the sample swap check (find_duplicate_arrays in
# R/idat_qc.R; DUPLICATE_* in qc/config.R)
cat("\nChecking for duplicate arrays of one person...\n")
person  <- ifelse(is.na(targets$GP2ID) | targets$GP2ID == "", targets$clinical_id, targets$GP2ID)
quality <- if (DUPLICATE_METRIC == "frac_dt_cg") sesame_qc$frac_dt_cg else -mean_detP
dups <- find_duplicate_arrays(rgSet, person, !samples_to_remove, quality,
                              targets$Sentrix_ID, sex_check$predicted_sex,
                              DUPLICATE_MIN_SNP_COR)
dup_replicate <- seq_len(nrow(targets)) %in% dups$index[dups$decision == "removed: replicate"]
dup_swap      <- seq_len(nrow(targets)) %in% dups$index[dups$decision == "removed: possible swap"]
cat("People with more than one array:", length(unique(dups$person)),
    "| replicates removed:", sum(dup_replicate),
    "| arrays removed as possible sample swaps:", sum(dup_swap), "\n")
if (nrow(dups) > 0) {
  dups <- data.frame(Sample = sample_names[dups$index],
                     targets[dups$index, c("GP2ID", "clinical_id", "Dataset",
                                           "Sentrix_ID", "Sentrix_Position")],
                     predicted_sex = sex_check$predicted_sex[dups$index],
                     mean_detP     = mean_detP[dups$index],
                     frac_dt_cg    = if (USE_SESAME_QC) sesame_qc$frac_dt_cg[dups$index] else NA,
                     dups[, c("n_arrays", "min_snp_cor", "same_sex", "decision")],
                     row.names = NULL)
  print(dups)
}
write.csv(dups, file.path(DIR_RESULTS_QC, "qc_duplicates.csv"), row.names = FALSE)
samples_to_remove <- samples_to_remove | dup_replicate | dup_swap

cat("Total samples removed:", sum(samples_to_remove), "\n")
cat("Samples remaining:", sum(!samples_to_remove), "\n")

keep          <- !samples_to_remove
targets_clean <- targets[keep, ]

# Per-sample QC metrics for all input samples: everything plotted in the
# qc_01 to qc_03 figures, plus which samples failed and were removed
qc_metrics <- data.frame(
  Sample = sample_names,
  targets %>% select(GP2ID, GP2sampleID, clinical_id, phenotype, sex,
                     Dataset, Batch, Sentrix_ID, Sentrix_Position),
  mMed               = qc$mMed,                 # qc_01
  uMed               = qc$uMed,                 # qc_01
  mean_detP          = mean_detP,               # qc_02
  frac_dt_cg         = if (USE_SESAME_QC) sesame_qc$frac_dt_cg else NA,   # qc_02b
  xMed               = sex_check$xMed,          # qc_03
  yMed               = sex_check$yMed,          # qc_03
  predicted_sex      = sex_check$predicted_sex,
  reported_sex_label = sex_check$reported_sex_label,
  sex_discordant     = sex_check$sex_discordant,
  sex_check_failed   = sex_check$sex_check_failed,  # X/Y copy number not finite
  failed_detection   = failed_samples,
  duplicate_replicate = dup_replicate,          # another array of the person was kept
  duplicate_swap     = dup_swap,                # arrays of the person disagree (qc_duplicates.csv)
  removed            = samples_to_remove,
  row.names = NULL
)

# Density curves of the QC-passed samples only
density_before <- list(x = density_before$x[, keep, drop = FALSE],
                       y = density_before$y[, keep, drop = FALSE])

# --- 5. Normalization --------------------------------------------------------

# Funnorm needs ~100 MB/sample of working memory on top of its input, so work
# out the probe filters that need the big objects (bead counts from the extended
# rgSet, detection p-values) now, then free everything before normalizing.
# Both filters are per probe, so computing them here gives the same result
# as after normalization.

# Probe annotation (probe name, bead addresses, chr, ...) for the array
ann <- getAnnotation(rgSet)

# Low bead count probes (used in 6a): < MIN_BEADS beads in > 5% of the kept
# samples (find_low_bead_probes in R/idat_qc.R)
low_bead_probes <- find_low_bead_probes(rgSet, ann, keep, min_beads = MIN_BEADS)

# Failed detection probes (used in 6c): detection p > DETECTION_P_THRESHOLD
# in more than FAILED_SAMPLE_CUTOFF of the kept samples
detP_clean <- detP[, keep, drop = FALSE]
failed_probe_names <- rownames(detP_clean)[
  rowSums(detP_clean > DETECTION_P_THRESHOLD) > (FAILED_SAMPLE_CUTOFF * ncol(detP_clean))]

# Slim RGChannelSet for Funnorm: only the Red/Green signal it uses (the
# extended rgSet also carries NBeads and SD matrices, ~2.5x the size)
rgSet_clean <- RGChannelSet(Green      = getGreen(rgSet)[, keep, drop = FALSE],
                            Red        = getRed(rgSet)[, keep, drop = FALSE],
                            colData    = colData(rgSet)[keep, ],
                            annotation = annotation(rgSet))

rm(rgSet, qc, detP, detP_clean, failed)
invisible(gc())

# Noob-normalized betas, all probes, for cell type deconvolution
# (preprocessing/1_cell_counts.R): the IDOL reference needs noob, not Funnorm,
# values. Noob works on each sample on its own, so it can run on the QC-passed
# samples here; all probes are kept so a different reference (other CpGs)
# doesn't need QC rerun
cat("\nNoob-normalizing for cell type deconvolution...\n")
saveRDS(getBeta(preprocessNoob(rgSet_clean)), BVALS_NOOB)
invisible(gc())
cat("Noob betas saved to:", BVALS_NOOB, "\n")

# Apply functional normalization
cat("\nNormalizing with preprocessFunnorm...\n")
mSetSq <- preprocessFunnorm(rgSet_clean)
cat("Normalized object dimensions:", dim(mSetSq), "\n")
rm(rgSet_clean); invisible(gc())

# Density curves AFTER normalization
beta_norm     <- getBeta(mSetSq)
density_after <- density_curves(beta_norm)

# 5b. Beta density outliers, scored on the normalized curves (before
# normalization, chip-level shifts that Funnorm removes dominate the scores)
cat("\nScoring beta density outliers...\n")
density_scores <- density_outlier_scores(density_after) %>%
  mutate(density_outlier = density_mid_peak > DENSITY_MID_PEAK_MAX)
density_outliers <- density_scores$Sample[density_scores$density_outlier]
cat("Density outliers (mid peak prominence >", DENSITY_MID_PEAK_MAX, "):",
    length(density_outliers), "\n")
if (length(density_outliers) > 0) {
  print(density_scores %>%
          filter(density_outlier) %>%
          left_join(qc_metrics %>% select(Sample, GP2ID, clinical_id, Dataset), by = "Sample"))
}

# Scores are NA for samples removed before normalization
qc_metrics <- qc_metrics %>%
  left_join(density_scores, by = "Sample")

# Outliers are removed after normalization, so they were still part of the
# Funnorm normalization of the other samples
cat("Removing density outliers:", REMOVE_DENSITY_OUTLIERS, "\n")
if (REMOVE_DENSITY_OUTLIERS && length(density_outliers) > 0) {
  mSetSq        <- mSetSq[, !colnames(mSetSq) %in% density_outliers]
  beta_norm     <- beta_norm[, !colnames(beta_norm) %in% density_outliers]
  targets_clean <- targets_clean[!basename(targets_clean$Basename) %in% density_outliers, ]
  qc_metrics$removed[qc_metrics$Sample %in% density_outliers] <- TRUE
  cat("Samples remaining:", ncol(mSetSq), "\n")
}

write.csv(qc_metrics, file.path(DIR_RESULTS_QC, "qc_sample_metrics.csv"), row.names = FALSE)
cat("Per-sample QC metrics saved\n")

# Save unfiltered betas for methylation clocks (clock CpGs may be removed by probe filters)
saveRDS(beta_norm, BVALS_UNFILTERED)
cat("Unfiltered beta values saved\n")
rm(beta_norm); invisible(gc())

# Save everything needed to redraw the QC figures: per-sample metrics, density
# curves (columns named by Sample, as in qc_metrics) and the thresholds used
saveRDS(list(samples        = qc_metrics,
             density_before = density_before,
             density_after  = density_after,
             params         = list(DATA_SOURCE              = DATA_SOURCE,
                                   ARRAY                    = array_type,
                                   DETECTION_P_THRESHOLD    = DETECTION_P_THRESHOLD,
                                   USE_SESAME_QC            = USE_SESAME_QC,
                                   SESAME_MIN_FRAC_DETECTED = SESAME_MIN_FRAC_DETECTED,
                                   DENSITY_MID_PEAK_MAX     = DENSITY_MID_PEAK_MAX,
                                   REMOVE_DENSITY_OUTLIERS  = REMOVE_DENSITY_OUTLIERS)),
        QC_FIGURE_DATA)
cat("QC figure data saved to:", QC_FIGURE_DATA, "\n")

# --- 6. Probe Filtering -------------------------------------------------------

cat("\nFiltering probes...\n")
n_probes_start <- nrow(mSetSq)

# 6a. Remove probes with low bead count (list computed in section 5)
cat("Removing low bead count probes...\n")
mSetSq <- mSetSq[!rownames(mSetSq) %in% low_bead_probes, ]
n_after_beads <- nrow(mSetSq)
cat("Probes removed (low bead count):",
    n_probes_start - n_after_beads, "\n")

# 6b. Remove cross-reactive probes (list from the array profile)
cat("Removing cross-reactive probes...\n")
n_before_xreact <- nrow(mSetSq)
cross_reactive <- profile$xreactive(ann)
mSetSq <- mSetSq[!rownames(mSetSq) %in% cross_reactive, ]
n_after_xreact <- nrow(mSetSq)
cat("Probes removed (cross-reactive):",
    n_before_xreact - n_after_xreact, "\n")

# 6c. Remove failed probes (list computed in section 5)
cat("Removing failed probes...\n")
mSetSq <- mSetSq[!rownames(mSetSq) %in% failed_probe_names, ]
n_after_failed <- nrow(mSetSq)
cat("Probes removed (failed detection):", n_after_xreact - n_after_failed, "\n")

# 6d. Remove SNP-overlapping probes
cat("Removing SNP-overlapping probes...\n")
mSetSq <- dropLociWithSnps(mSetSq)
n_after_snp <- nrow(mSetSq)
cat("Probes removed (SNP-overlapping):", n_after_failed - n_after_snp, "\n")

# 6e. Remove sex chromosome probes
cat("Removing sex chromosome probes...\n")
sex_probes <- ann$Name[ann$chr %in% c("chrX", "chrY")]
mSetSq     <- mSetSq[!rownames(mSetSq) %in% sex_probes, ]
n_after_sex <- nrow(mSetSq)
cat("Probes removed (sex chromosomes):", n_after_snp - n_after_sex, "\n")

cat("Total probes removed:", n_probes_start - n_after_sex, "\n")
cat("Final probe count:", n_after_sex, "\n")

# --- 7. Calculate M/Beta values and Save QC-passed data -------------------------

cat("\nSaving QC-passed data...\n")

# 7a. EPICv2 replicate probes (several probes for one site) averaged to one
# value per site (COLLAPSE_REPLICATE_PROBES; collapse_replicate_probes in
# R/mvalues.R). The map of which probes were averaged is always written
# (empty if none), so later steps can tell collapsed sites apart
beta_qc <- getBeta(mSetSq)
replicate_map <- data.frame(site = character(0), probe = character(0), kept = character(0))
if (COLLAPSE_REPLICATE_PROBES) {
  collapsed     <- collapse_replicate_probes(beta_qc)
  beta_qc       <- collapsed$beta
  replicate_map <- collapsed$map
  rm(collapsed)
  cat("Replicate probes averaged:", nrow(replicate_map), "probes into",
      length(unique(replicate_map$site)), "sites | rows:", nrow(beta_qc), "\n")
}
write.csv(replicate_map, REPLICATE_PROBES, row.names = FALSE)

cat("\nCalculating M values...\n")
# M = logit2(beta), as minfi's getM; betas of 0/1 give -Inf/Inf (R/mvalues.R)
mVals <- cap_infinite_m(log2(beta_qc / (1 - beta_qc)))
cat("M values dimensions:", dim(mVals), "\n")
saveRDS(mVals, MVALS_QC)
cat("M values saved\n")

# Outputs no later step reads (SAVE_BVALS, SAVE_MSET_QC in qc/config.R)
if (SAVE_BVALS) {
  saveRDS(beta_qc, file.path(DIR_RESULTS_QC, "bVals.rds"))
  cat("Beta values saved\n")
}
if (SAVE_MSET_QC) {
  saveRDS(mSetSq, MSET_QC)
  cat("Normalized, filtered GenomicRatioSet saved\n")
}

# Save cleaned sample sheet
write.csv(targets_clean, SAMPLE_SHEET_QC, row.names = FALSE)

# Save QC summary (progressive counts)
qc_summary <- data.frame(
  step = c("Input samples",
           if (USE_SESAME_QC) "Failed detection (SeSAMe pOOBAH)" else "Failed detection (minfi mean p-value)",
           if (REMOVE_SEX_DISCORDANT) "Sex discordant (removed)" else "Sex discordant (kept)",
           "Duplicate arrays: replicates removed",
           "Duplicate arrays: possible sample swaps removed",
           if (REMOVE_DENSITY_OUTLIERS) "Density outliers (removed)" else "Density outliers (kept)",
           "Final samples",
           "Input probes",
           "Low bead count probes removed",
           "Cross-reactive probes removed",
           "Failed probes removed",
           "SNP probes removed",
           "Sex chromosome probes removed",
           "Replicate probes averaged into their site",
           "Final probes"),
  n    = c(nrow(targets),
           sum(failed_samples),
           sum(sex_discordant),
           sum(dup_replicate),
           sum(dup_swap),
           length(density_outliers),
           nrow(targets_clean),
           n_probes_start,
           n_probes_start - n_after_beads,
           n_before_xreact - n_after_xreact,
           n_after_xreact - n_after_failed,
           n_after_failed - n_after_snp,
           n_after_snp - n_after_sex,
           n_after_sex - nrow(mVals),
           nrow(mVals))
)

write.csv(qc_summary,
          file.path(DIR_RESULTS_QC, "qc_summary.csv"),
          row.names = FALSE)

cat("QC summary saved\n")
cat("\nQC pipeline complete!\n")
cat("Results saved to:", DIR_RESULTS_QC, "\n")
