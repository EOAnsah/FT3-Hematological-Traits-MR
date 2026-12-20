# ============================================================
# FT3 and hematological traits
# Reverse MR-PRESSO sensitivity analysis
#
# Provenance: reconstructed from documented methods
# and archived MR-PRESSO results.
# Original random seed not confirmed.
# Numerical reproduction has not been tested.
# ============================================================

suppressPackageStartupMessages({
  library(MRPRESSO)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(paste(
    "Usage: Rscript 03_reverse_MR_PRESSO.R",
    "<harmonized.rds> <output_dir>"
  ))
}

INPUT <- args[1]
OUT <- args[2]

stopifnot(file.exists(INPUT))

dir.create(OUT, recursive = TRUE,
           showWarnings = FALSE)

# 1. Load harmonized data

dat <- as.data.frame(readRDS(INPUT))

dat <- dat[!is.na(dat$mr_keep) & dat$mr_keep, ]

stopifnot(
  nrow(dat) == 995L,
  length(unique(dat$id.exposure)) == 7L,
  !anyDuplicated(dat[c("id.exposure", "SNP")])
)

# 2. Analysis parameters

N_SIM <- 10000L
ALPHA <- 0.05

# Provisional reproducibility seed
set.seed(2026)

# 3. Split by hematological exposure

dat_list <- split(dat, dat$id.exposure)

# 4. Run MR-PRESSO

results <- lapply(dat_list, function(x) {

  MRPRESSO::mr_presso(
    BetaOutcome = "beta.outcome",
    BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome",
    SdExposure = "se.exposure",
    OUTLIERtest = TRUE,
    DISTORTIONtest = TRUE,
    data = x,
    NbDistribution = N_SIM,
    SignifThreshold = ALPHA
  )

})

# 5. Save complete results

saveRDS(
  results,
  file.path(
    OUT,
    "Reverse_MR_PRESSO_Complete_Results.rds"
  )
)

# 6. Extract global test results

global_results <- do.call(
  rbind,
  lapply(names(results), function(id) {

    test <- results[[id]][["MR-PRESSO results"]][["Global Test"]]

    data.frame(
      id.exposure = id,
      Exposure = unique(dat_list[[id]]$exposure),
      nSNP = nrow(dat_list[[id]]),
      RSSobs = test$RSSobs,
      Pvalue = as.character(test$Pvalue),
      stringsAsFactors = FALSE
    )

  })
)

write.csv(
  global_results,
  file.path(OUT, "Reverse_MR_PRESSO_Global.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(OUT, "SessionInfo.txt")
)
