# ============================================================
# FT3 and hematological traits
# Export archived multivariable MR results
#
# Provenance: original completed MVMR analytical checkpoints.
# This script does not estimate causal effects or refit models.
# ============================================================

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(paste(
    "Usage: Rscript 01_Export_MVMR_Checkpoints.R",
    "<MVMR_root> <output_dir>"
  ))
}

ROOT <- normalizePath(args[1], mustWork = TRUE)
OUT <- args[2]

dir.create(OUT, recursive = TRUE,
           showWarnings = FALSE)

# 1. Original analytical checkpoints

checkpoints <- c(

  Step10 = paste0(
    "07_harmonised_data/",
    "Step10_Harmonisation_Checkpoint.rds"
  ),

  Step11 = paste0(
    "08_primary_results/",
    "Step11_MVMR_IVW_Checkpoint.rds"
  ),

  Step12 = paste0(
    "09_sensitivity_analyses/MVMR_Egger/",
    "Step12_MVMR_Egger_Checkpoint.rds"
  ),

  Step13 = paste0(
    "09_sensitivity_analyses/MVMR_Median/",
    "Step13_MVMR_Median_Checkpoint.rds"
  ),

  Step14 = paste0(
    "09_sensitivity_analyses/MVMR_Q_Minimisation/",
    "Step14_Qmin_Checkpoint.rds"
  ),

  Step15A = paste0(
    "02_sampling_covariance/SNP_specific_covariance/",
    "Step15A_SNP_Covariance_Checkpoint.rds"
  ),

  Step15B = paste0(
    "02_sampling_covariance/Covariance_Informed_Strength/",
    "Step15B_Covariance_Informed_Strength_Checkpoint.rds"
  ),

  Step15C = paste0(
    "09_sensitivity_analyses/Covariance_Informed_Heterogeneity/",
    "Step15C_Covariance_Informed_Heterogeneity_Checkpoint.rds"
  ),

  Step16A = paste0(
    "09_sensitivity_analyses/Instrument_Sensitivity/Step16A/",
    "Step16A_Common_Instrument_Checkpoint.rds"
  ),

  Step16B = paste0(
    "09_sensitivity_analyses/Instrument_Sensitivity/Step16B/",
    "Step16B_Influential_SNP_Checkpoint.rds"
  ),

  Step16 = paste0(
    "09_sensitivity_analyses/Instrument_Sensitivity/",
    "Step16_Instrument_Sensitivity_Checkpoint.rds"
  ),

  Step17 = paste0(
    "10_univariable_comparison/",
    "Step17_UVMR_MVMR_Comparison_Checkpoint.rds"
  ),

  Step18 = paste0(
    "18_publication_outputs/",
    "Step18_Final_Publication_Checkpoint.rds"
  )
)

paths <- file.path(ROOT, checkpoints)

if (!all(file.exists(paths))) {
  stop(
    "Missing checkpoints: ",
    paste(checkpoints[!file.exists(paths)], collapse = "; ")
  )
}

# 2. Expected dimensions of principal results

expected <- c(
  Step11 = 49L,
  Step12 = 49L,
  Step13 = 49L,
  Step14 = 588L,
  Step15C = 252L,
  Step16A = 70L,
  Step16B = 98L
)

manifest <- list()

# 3. Export original tabular objects

for (step in names(checkpoints)) {

  x <- readRDS(file.path(ROOT, checkpoints[[step]]))

  if (step %in% names(expected)) {
    stopifnot(nrow(x$results) == expected[[step]])
  }

  step_dir <- file.path(OUT, step)

  dir.create(step_dir, recursive = TRUE,
             showWarnings = FALSE)

  for (nm in names(x)) {

    obj <- x[[nm]]

    if (!is.data.frame(obj)) next

    if (any(vapply(obj, is.list, logical(1)))) {
      warning("Skipping list-column object: ", step, "/", nm)
      next
    }

    filename <- paste0(nm, ".csv")

    fwrite(
      obj,
      file.path(step_dir, filename)
    )

    manifest[[length(manifest) + 1L]] <- data.table(
      Step = step,
      Source_checkpoint = checkpoints[[step]],
      Original_object = nm,
      Rows = nrow(obj),
      Columns = ncol(obj),
      Exported_file = paste0(step, "/", filename),
      Provenance = "Original archived results",
      Reestimated = FALSE
    )
  }

  cat(step, ": exported\n")

  rm(x)
}

# 4. Export provenance manifest

manifest <- rbindlist(manifest)

fwrite(
  manifest,
  file.path(OUT, "MVMR_Export_Manifest.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT, "Export_SessionInfo.txt")
)

cat("Checkpoints processed:", length(checkpoints), "\n")
cat("Tables exported:", nrow(manifest), "\n")
cat("No statistical analyses rerun.\n")
