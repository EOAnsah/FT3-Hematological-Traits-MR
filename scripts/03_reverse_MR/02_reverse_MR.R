# ============================================================
# FT3 and hematological traits
# Primary reverse Mendelian randomization
#
# Provenance: reconstructed from documented analytical methods
# and archived harmonized data and result files.
# Not the exact original production script.
# Numerical reproduction has not been tested.
# ============================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(paste(
    "Usage: Rscript 02_reverse_MR.R",
    "<harmonized.rds> <output_dir>"
  ))
}

INPUT <- args[1]
OUT <- args[2]

stopifnot(file.exists(INPUT))

primary_dir <- file.path(OUT, "Primary_MR")
sensitivity_dir <- file.path(OUT, "Sensitivity")

dir.create(primary_dir, recursive = TRUE,
           showWarnings = FALSE)

dir.create(sensitivity_dir, recursive = TRUE,
           showWarnings = FALSE)

# 1. Load harmonized reverse MR data

dat <- as.data.frame(readRDS(INPUT))

dat <- dat[!is.na(dat$mr_keep) & dat$mr_keep, ]

stopifnot(
  nrow(dat) == 995L,
  length(unique(dat$id.exposure)) == 7L,
  !anyDuplicated(dat[c("id.exposure", "SNP")])
)

# 2. Primary MR estimators

# Provisional reproducibility seed.
# Original primary-analysis seed was not recovered.

set.seed(2026)

methods <- c(
  "mr_ivw",
  "mr_weighted_median",
  "mr_egger_regression",
  "mr_simple_mode",
  "mr_weighted_mode"
)

results <- mr(dat, method_list = methods)

stopifnot(nrow(results) == 35L)

write.csv(
  results,
  file.path(primary_dir, "Reverse_MR_All_Methods.csv"),
  row.names = FALSE
)

saveRDS(
  results,
  file.path(primary_dir, "Reverse_MR_All_Methods.rds")
)

# 3. Multiple-testing correction for primary IVW

ivw <- results[
  results$method == "Inverse variance weighted", ]

stopifnot(nrow(ivw) == 7L)

ivw$FDR <- p.adjust(ivw$pval, method = "BH")
ivw$Bonferroni <- p.adjust(ivw$pval, method = "bonferroni")

write.csv(
  ivw,
  file.path(
    primary_dir,
    "Reverse_MR_Primary_IVW_FDR_Bonferroni.csv"
  ),
  row.names = FALSE
)

# 4. Heterogeneity

heterogeneity <- mr_heterogeneity(
  dat,
  method_list = c("mr_ivw", "mr_egger_regression")
)

# 5. Horizontal pleiotropy

pleiotropy <- mr_pleiotropy_test(dat)

# 6. Leave-one-out analysis

loo <- mr_leaveoneout(dat, method = mr_ivw)

# 7. Single-SNP analysis

single_snp <- mr_singlesnp(
  dat,
  single_method = "mr_wald_ratio",
  all_method = c("mr_ivw", "mr_egger_regression")
)

# 8. Steiger directionality

steiger <- directionality_test(dat)

# 9. Export sensitivity results

outputs <- list(
  Reverse_MR_Heterogeneity = heterogeneity,
  Reverse_MR_Egger_Intercept = pleiotropy,
  Reverse_MR_Leave_One_Out = loo,
  Reverse_MR_Single_SNP = single_snp,
  Reverse_MR_Steiger_Directionality = steiger
)

for (nm in names(outputs)) {
  write.csv(
    outputs[[nm]],
    file.path(sensitivity_dir, paste0(nm, ".csv")),
    row.names = FALSE
  )
}

capture.output(
  sessionInfo(),
  file = file.path(OUT, "SessionInfo.txt")
)
