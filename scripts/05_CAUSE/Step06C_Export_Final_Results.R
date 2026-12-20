# ============================================================
# FT3 and hematological traits
# Export original completed CAUSE results
#
# This script exports archived results without model refitting.
# Provenance: original Step06C final CAUSE checkpoint.
# ============================================================

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(paste(
    "Usage: Rscript Step06C_Export_Final_Results.R",
    "<final_checkpoint.rds> <output_dir>"
  ))
}

INPUT <- args[1]
OUT <- args[2]

stopifnot(file.exists(INPUT))

dir.create(OUT, recursive = TRUE,
           showWarnings = FALSE)

x <- readRDS(INPUT)

stopifnot(
  isTRUE(x$analysis_completed),
  nrow(x$primary) == 6L,
  nrow(x$all_comparisons) == 21L,
  nrow(x$diagnostics) == 10140L,
  nrow(x$sensitivity) == 1L,
  nrow(x$publication) == 6L
)

outputs <- c(
  primary = "01_CAUSE_Primary_Results.csv",
  all_comparisons = "02_All_Model_Comparisons.csv",
  diagnostics = "03_SNP_Level_Pareto_Diagnostics.csv",
  sensitivity = "04_Pareto_Sensitivity_Results.csv",
  publication = "05_CAUSE_Publication_Table.csv"
)

for (nm in names(outputs)) {

  fwrite(
    x[[nm]],
    file.path(OUT, outputs[[nm]])
  )
}

capture.output(
  print(x$correction),
  print(x$pval_threshold),
  print(x$LD_r2),
  print(x$LD_window_kb),
  print(x$nuisance_sample),
  file = file.path(OUT, "CAUSE_Analysis_Parameters.txt")
)

cat("Archived CAUSE results exported successfully.\\n")
cat("No models refitted.\\n")
