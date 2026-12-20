# ============================================================
# FT3 and hematological traits
# Forward Mendelian randomization
# Reconstructed from archived analytical inputs
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
    stop("Usage: Rscript 01_forward_MR.R harmonized.rds output_dir")
}

suppressPackageStartupMessages(library(TwoSampleMR))

dat <- readRDS(args[1])
out_dir <- args[2]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required <- c(
    "SNP", "id.exposure", "id.outcome",
    "beta.exposure", "beta.outcome",
    "se.exposure", "se.outcome", "mr_keep"
)

stopifnot(all(required %in% names(dat)))

dat <- dat[dat$mr_keep %in% TRUE, ]

stopifnot(
    nrow(dat) == 150L,
    length(unique(dat$id.outcome)) == 25L,
    all(table(dat$id.outcome) == 6L),
    !anyDuplicated(dat[c("id.outcome", "SNP")])
)

# Five MR estimators
methods <- c(
    "mr_ivw",
    "mr_weighted_median",
    "mr_egger_regression",
    "mr_simple_mode",
    "mr_weighted_mode"
)

set.seed(2026)

results <- mr(dat, method_list = methods)

stopifnot(nrow(results) == 125L)

# Primary IVW analysis
ivw <- results[
    results$method == "Inverse variance weighted", 
]

stopifnot(nrow(ivw) == 25L)

ivw$FDR <- p.adjust(ivw$pval, method = "BH")
ivw$Bonferroni <- p.adjust(
    ivw$pval, method = "bonferroni"
)

# Sensitivity analyses
heterogeneity <- mr_heterogeneity(
    dat,
    method_list = c("mr_ivw", "mr_egger_regression")
)

pleiotropy <- mr_pleiotropy_test(dat)

loo <- mr_leaveoneout(dat)

single_snp <- mr_singlesnp(dat)

steiger <- directionality_test(dat)

# Export analytical results
outputs <- list(
    Forward_MR_All_Methods = results,
    Forward_MR_IVW = ivw,
    Forward_MR_Heterogeneity = heterogeneity,
    Forward_MR_Pleiotropy = pleiotropy,
    Forward_MR_Leave_One_Out = loo,
    Forward_MR_Single_SNP = single_snp,
    Forward_MR_Steiger = steiger
)

for (nm in names(outputs)) {
    write.csv(
        outputs[[nm]],
        file.path(out_dir, paste0(nm, ".csv")),
        row.names = FALSE
    )
}

capture.output(
    sessionInfo(),
    file = file.path(out_dir, "SessionInfo.txt")
)

cat("\nForward MR analysis completed.\n")
cat("Outcomes:", length(unique(dat$id.outcome)), "\n")
cat("MR estimates:", nrow(results), "\n")
