# ============================================================
# FT3 and hematological traits
# Bidirectional CAUSE analysis
#
# Provenance: reconstructed from documented production methods.
# Original CAUSE version: 1.2.0.335
# Original seed: 2026
# Numerical reproduction has not been tested.
# ============================================================

suppressPackageStartupMessages({
  library(cause)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4L) {
  stop(paste(
    "Usage: Rscript Step05C_06A_Fit_CAUSE.R",
    "<nuisance_sample.tsv.gz>",
    "<independent_snps_data.tsv.gz>",
    "<direction>",
    "<output_dir>"
  ))
}

NUISANCE_FILE <- args[1]
ANALYSIS_FILE <- args[2]
DIRECTION <- args[3]
OUT <- args[4]

stopifnot(
  file.exists(NUISANCE_FILE),
  file.exists(ANALYSIS_FILE),
  DIRECTION %in% c(
    "Hb_to_FT3", "Hct_to_FT3", "RBC_to_FT3",
    "FT3_to_Hb", "FT3_to_Hct", "FT3_to_RBC"
  )
)

dir.create(OUT, recursive = TRUE,
           showWarnings = FALSE)

# 1. Read direction-specific CAUSE inputs
#
# Required columns:
# snp, beta_hat_1, seb1, beta_hat_2, seb2
#
# Trait 1 must be the exposure.
# Trait 2 must be the outcome.
# Both input files must use the same direction.

read_cause_input <- function(path) {

  dat <- as.data.frame(fread(path))

  required <- c(
    "snp",
    "beta_hat_1",
    "seb1",
    "beta_hat_2",
    "seb2"
  )

  stopifnot(
    all(required %in% names(dat)),
    !anyDuplicated(dat$snp),
    all(complete.cases(dat[required])),
    all(dat$seb1 > 0),
    all(dat$seb2 > 0)
  )

  new_cause_data(dat[required])
}

X_nuisance <- read_cause_input(NUISANCE_FILE)
X_analysis <- read_cause_input(ANALYSIS_FILE)

# 2. Estimate nuisance parameters

stopifnot(nrow(X_nuisance) == 1000000L)

set.seed(2026)

params <- est_cause_params(
  X_nuisance,
  X_nuisance$snp
)

saveRDS(
  params,
  file.path(OUT, paste0(DIRECTION, "_Params.rds"))
)

# 3. Check expected independent instrument counts

expected <- c(
  Hb_to_FT3 = 1854L,
  Hct_to_FT3 = 1921L,
  RBC_to_FT3 = 2084L,
  FT3_to_Hb = 1427L,
  FT3_to_Hct = 1427L,
  FT3_to_RBC = 1427L
)

stopifnot(
  nrow(X_analysis) == expected[[DIRECTION]]
)

# 4. Fit CAUSE models

set.seed(2026)

fit <- cause::cause(
  X = X_analysis,
  variants = X_analysis$snp,
  param_ests = params,
  pval_thresh = 0.001,
  qalpha = 1,
  qbeta = 10
)

# 5. Save complete model object

saveRDS(
  fit,
  file.path(OUT, paste0(DIRECTION, "_CAUSE_Model.rds"))
)

# 6. Export model comparisons

elpd <- as.data.frame(fit$elpd)

write.csv(
  elpd,
  file.path(OUT, paste0(DIRECTION, "_ELPD.csv")),
  row.names = FALSE
)

capture.output(
  summary(fit),
  file = file.path(OUT, paste0(DIRECTION, "_Summary.txt"))
)

capture.output(
  sessionInfo(),
  file = file.path(OUT, paste0(DIRECTION, "_SessionInfo.txt"))
)
