# ============================================================
# FT3 and hematological traits
# Forward MR-PRESSO sensitivity analysis
# Reconstructed from archived harmonized data
#
# 10,000 simulations inferred from archived P-value resolution.
# Seed 2026 introduced for reproducibility.
# Original random seed remains unknown.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 2L)

suppressPackageStartupMessages(library(MRPRESSO))

dat <- readRDS(args[1])
out_dir <- args[2]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- dat[dat$mr_keep %in% TRUE, ]

stopifnot(
    nrow(dat) == 150L,
    length(unique(dat$id.outcome)) == 25L,
    all(table(dat$id.outcome) == 6L)
)

N_SIM <- 10000L
ALPHA <- 0.05

set.seed(2026)

groups <- split(dat, dat$id.outcome)

results <- lapply(groups, function(d) {

    cat("Processing:", d$outcome[1], "\n")

    MRPRESSO::mr_presso(
        BetaOutcome = "beta.outcome",
        BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome",
        SdExposure = "se.exposure",
        OUTLIERtest = TRUE,
        DISTORTIONtest = TRUE,
        data = as.data.frame(d),
        NbDistribution = N_SIM,
        SignifThreshold = ALPHA
    )
})

saveRDS(
    results,
    file.path(out_dir, "Forward_PRESSO_Complete.rds")
)

tab <- do.call(rbind, lapply(names(results), function(id) {

    tests <- results[[id]][["MR-PRESSO results"]]
    global <- tests[["Global Test"]]

    data.frame(
        Outcome_ID = id,
        Outcome = groups[[id]]$outcome[1],
        RSSobs = as.numeric(global$RSSobs),
        Global_P = as.character(global$Pvalue),
        Outlier_Test_Available =
            "Outlier Test" %in% names(tests),
        Distortion_Test_Available =
            "Distortion Test" %in% names(tests)
    )
}))

write.csv(
    tab,
    file.path(out_dir, "Forward_PRESSO_Global.csv"),
    row.names = FALSE
)

capture.output(
    sessionInfo(),
    file = file.path(out_dir, "SessionInfo.txt")
)

cat("\nMR-PRESSO analysis completed.\n")
