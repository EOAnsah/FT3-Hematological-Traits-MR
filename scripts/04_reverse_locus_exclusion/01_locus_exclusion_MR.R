# ============================================================
# FT3 and hematological traits
# Reverse MR locus-exclusion sensitivity analysis
#
# Provenance: reconstructed from documented methods and
# the original Step04 final instrument-set checkpoint.
# Upstream genomic annotation is not reproduced here.
# Numerical reproduction has not been tested.
# ============================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(paste(
    "Usage: Rscript 01_locus_exclusion_MR.R",
    "<instrument_sets.rds> <output_dir>"
  ))
}

INPUT <- args[1]
OUT <- args[2]

stopifnot(file.exists(INPUT))

dir.create(OUT, recursive = TRUE,
           showWarnings = FALSE)

# 1. Load original instrument sets

checkpoint <- readRDS(INPUT)
sets <- checkpoint$instrument_sets

expected_counts <- c(
  S0 = 995L,
  S1 = 991L,
  S2 = 989L,
  S3 = 956L,
  S4 = 839L,
  S5 = 922L,
  S6 = 906L,
  S7 = 893L
)

stopifnot(
  identical(names(sets), names(expected_counts)),
  all(vapply(sets, nrow, integer(1)) == expected_counts)
)

# 2. Analysis parameters

methods <- c(
  "mr_ivw_mre",
  "mr_weighted_median",
  "mr_egger_regression",
  "mr_weighted_mode"
)

# Provisional seed; original seed not independently confirmed.
set.seed(20261115)

mr_list <- list()
het_list <- list()
pleio_list <- list()

# 3. Analyse each instrument set

for (nm in names(sets)) {

  dat <- as.data.frame(sets[[nm]])

  stopifnot(
    all(dat$mr_keep),
    length(unique(dat$id.exposure)) == 7L,
    !anyDuplicated(dat[c("id.exposure", "SNP")])
  )

  res <- as.data.table(
    mr(dat, method_list = methods)
  )

  res[, Instrument_Set := nm]

  res[, FDR := p.adjust(pval, method = "BH"),
      by = method]

  res[, Bonferroni := p.adjust(
    pval, method = "bonferroni"
  ), by = method]

  # Method-specific confidence intervals

  res[, Critical_value := qnorm(0.975)]

  res[grepl("Egger", method, ignore.case = TRUE),
      Critical_value := qt(0.975, df = nsnp - 2)]

  res[grepl("mode", method, ignore.case = TRUE),
      Critical_value := qt(0.975, df = nsnp - 1)]

  res[, CI_lower := b - Critical_value * se]
  res[, CI_upper := b + Critical_value * se]

  mr_list[[nm]] <- res

  het <- as.data.table(
    mr_heterogeneity(
      dat,
      method_list = c(
        "mr_ivw_mre",
        "mr_egger_regression"
      )
    )
  )

  het[, Instrument_Set := nm]
  het_list[[nm]] <- het

  pleio <- as.data.table(
    mr_pleiotropy_test(dat)
  )

  pleio[, Instrument_Set := nm]
  pleio_list[[nm]] <- pleio
}

# 4. Consolidate results

mr_results <- rbindlist(mr_list)
heterogeneity <- rbindlist(het_list)
pleiotropy <- rbindlist(pleio_list)

ivw_results <- mr_results[
  grepl("Inverse variance weighted", method,
        ignore.case = TRUE)
]

stopifnot(
  nrow(mr_results) == 224L,
  nrow(ivw_results) == 56L,
  nrow(heterogeneity) == 112L,
  nrow(pleiotropy) == 56L
)

# 5. Compare sensitivity estimates with original instruments

baseline <- ivw_results[
  Instrument_Set == "S0",
  .(
    id.exposure,
    Baseline_beta = b,
    Baseline_SE = se,
    Baseline_P = pval,
    Baseline_nSNP = nsnp
  )
]

comparison <- merge(
  ivw_results,
  baseline,
  by = "id.exposure",
  all.x = TRUE
)

comparison[, SNPs_excluded := Baseline_nSNP - nsnp]

comparison[, Beta_change := b - Baseline_beta]

comparison[, Percent_change_beta := fifelse(
  abs(Baseline_beta) > .Machine$double.eps,
  100 * Beta_change / abs(Baseline_beta),
  NA_real_
)]

comparison[, Direction_agreement :=
  sign(b) == sign(Baseline_beta)]

# 6. Export results

fwrite(mr_results,
       file.path(OUT, "01_All_MR_Results.csv"))

fwrite(ivw_results,
       file.path(OUT, "02_IVW_Results.csv"))

fwrite(heterogeneity,
       file.path(OUT, "03_Heterogeneity.csv"))

fwrite(pleiotropy,
       file.path(OUT, "04_Egger_Intercept.csv"))

fwrite(comparison,
       file.path(OUT, "05_IVW_Comparison.csv"))

fwrite(checkpoint$definitions,
       file.path(OUT, "Instrument_Set_Definitions.csv"))

fwrite(checkpoint$instrument_summary,
       file.path(OUT, "Instrument_Set_Summary.csv"))

saveRDS(
  list(
    mr_results = mr_results,
    ivw_results = ivw_results,
    heterogeneity = heterogeneity,
    pleiotropy = pleiotropy,
    comparison = comparison
  ),
  file.path(OUT, "Step05_Reconstructed_MR_Checkpoint.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT, "SessionInfo.txt")
)
