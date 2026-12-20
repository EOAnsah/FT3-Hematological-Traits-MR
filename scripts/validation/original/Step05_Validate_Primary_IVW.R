
PROJECT <- Sys.getenv("PROJECT")

WORKSPACE <- file.path(
    PROJECT,
    "Outputs/FT3/FT3_complete_workspace.RData"
)

OUT <- file.path(
    PROJECT,
    "Outputs/FT3/Sensitivity_7SNP"
)

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ws <- new.env()

load(WORKSPACE, envir = ws)

# ==================================================
# 1. Recover original harmonized dataset
# ==================================================

dat <- ws$harm_ft3_keep

stopifnot(
    nrow(dat) == 150,
    length(unique(dat$SNP)) == 6,
    length(unique(dat$id.outcome)) == 25,
    all(dat$mr_keep),
    all(table(dat$id.outcome) == 6),
    !anyDuplicated(dat[c("SNP", "id.outcome")])
)

cat("\n===== PRIMARY DATA VALIDATION =====\n")
cat("Harmonized associations:", nrow(dat), "\n")
cat("Unique instruments:", length(unique(dat$SNP)), "\n")
cat("Unique outcomes:", length(unique(dat$id.outcome)), "\n")

# ==================================================
# 2. Multiplicative random-effects IVW
# ==================================================

fit_ivw <- function(d) {

    stopifnot(
        all(is.finite(d$beta.exposure)),
        all(is.finite(d$beta.outcome)),
        all(is.finite(d$se.outcome)),
        all(d$se.outcome > 0),
        nrow(d) > 1
    )

    fit <- lm(
        beta.outcome ~ 0 + beta.exposure,
        weights = 1 / se.outcome^2,
        data = d
    )

    b <- unname(coef(fit)[1])

    Q <- sum(
        (d$beta.outcome - b * d$beta.exposure)^2 /
        d$se.outcome^2
    )

    df <- nrow(d) - 1

    phi <- max(1, Q / df)

    se <- sqrt(
        phi /
        sum(d$beta.exposure^2 / d$se.outcome^2)
    )

    p <- 2 * pnorm(-abs(b / se))

    data.frame(
        id.outcome = d$id.outcome[1],
        outcome = d$outcome[1],
        nsnp = nrow(d),
        b_reproduced = b,
        se_reproduced = se,
        p_reproduced = p,
        Q = Q,
        Q_df = df,
        Q_pval = pchisq(Q, df, lower.tail = FALSE)
    )
}

reproduced <- do.call(
    rbind,
    lapply(split(dat, dat$id.outcome), fit_ivw)
)

# ==================================================
# 3. Compare with original published estimates
# ==================================================

original <- read.csv(
    file.path(
        PROJECT,
        "Outputs/FT3/Tables/FT3_IVW_FDR_Bonferroni.csv"
    ),
    check.names = FALSE
)

stopifnot(
    nrow(original) == 25,
    !anyDuplicated(original$id.outcome)
)

comparison <- merge(
    reproduced,
    original[c("id.outcome", "b", "se", "pval")],
    by = "id.outcome"
)

stopifnot(nrow(comparison) == 25)

comparison$beta_difference <-
    abs(comparison$b_reproduced - comparison$b)

comparison$se_difference <-
    abs(comparison$se_reproduced - comparison$se)

comparison$p_difference <-
    abs(comparison$p_reproduced - comparison$pval)

comparison$PASS <-
    comparison$beta_difference < 1e-10 &
    comparison$se_difference < 1e-10 &
    comparison$p_difference < 1e-10

cat("\n===== PRIMARY IVW REPRODUCIBILITY =====\n")

print(
    comparison[c(
        "id.outcome",
        "b",
        "b_reproduced",
        "se_difference",
        "p_difference",
        "PASS"
    )],
    row.names = FALSE
)

cat(
    "\nValidated outcomes:",
    sum(comparison$PASS),
    "/", nrow(comparison), "\n"
)

cat(
    "Maximum beta difference:",
    max(comparison$beta_difference), "\n"
)

cat(
    "Maximum SE difference:",
    max(comparison$se_difference), "\n"
)

cat(
    "Maximum P difference:",
    max(comparison$p_difference), "\n"
)

write.csv(
    comparison,
    file.path(OUT, "Step05_Primary_IVW_Validation.csv"),
    row.names = FALSE
)

# ==================================================
# 4. Recover seventh exposure instrument
# ==================================================

cat("\n===== SEVENTH EXPOSURE INSTRUMENT =====\n")

exp7 <- ws$exp_dat[
    ws$exp_dat$SNP == "rs7033661",
]

print(exp7)

# ==================================================
# 5. Inspect original outcome lists
# ==================================================

cat("\n===== OUTCOME LIST INSPECTION =====\n")

for (object_name in c(
    "all_outcomes",
    "csv_list",
    "outcome_lists",
    "excel_list"
)) {

    x <- get(object_name, envir = ws)

    cat("\nOBJECT:", object_name, "\n")
    cat("Number of elements:", length(x), "\n")

    for (j in seq_along(x)) {

        d <- x[[j]]

        nm <- if (is.null(names(x))) {
            as.character(j)
        } else {
            names(x)[j]
        }

        cat("\nDataset:", nm, "\n")
        cat("Class:", paste(class(d), collapse = ", "), "\n")

        if (!is.data.frame(d)) next

        cat("Rows:", nrow(d), "\n")
        cat("Columns:", paste(names(d), collapse = ", "), "\n")

        hits <- rep(FALSE, nrow(d))

        for (column in names(d)) {

            if (is.character(d[[column]]) ||
                is.factor(d[[column]])) {

                hits <- hits |
                    (!is.na(d[[column]]) &
                     d[[column]] == "rs7033661")
            }
        }

        cat("rs7033661 matches:", sum(hits), "\n")

        if (any(hits)) {
            print(d[hits, , drop = FALSE])
        }
    }
}

# ==================================================
# 6. Inspect original source information
# ==================================================

cat("\n===== ORIGINAL OUTCOME FILE PATHS =====\n")

print(ws$outcome_files)
print(ws$file_paths)

cat("\n===== ORIGINAL OUTCOME READER =====\n")

print(body(ws$read_outcome_file))

# ==================================================
# 7. Save recovered primary data
# ==================================================

saveRDS(
    dat,
    file.path(OUT, "Original_6SNP_Harmonized.rds")
)

saveRDS(
    exp7,
    file.path(OUT, "rs7033661_Exposure.rds")
)

cat("\n===== STEP 05 COMPLETE =====\n")
cat("Output directory:", OUT, "\n")

