# ============================================================
# FT3 and hematological traits
# Seven-SNP instrument sensitivity analysis
#
# Provenance: original RStudio history, lines 8672-8867.
# Recovery: restored two missing closing parentheses.
# Portability: command-line paths and separate output directory.
# Removed machine-specific interactive directory opening.
# Statistical methods retained from the original script.
# ============================================================

library(TwoSampleMR)
library(ieugwasr)
library(data.table)
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4L) {
    stop(paste(
        "Usage: Rscript 01_seven_SNP_sensitivity.R",
        "<input_dir> <output_dir> <reference_prefix> <plink>"
    ))
}

INPUT <- args[1]
OUT <- args[2]
REF <- args[3]
PLINK <- args[4]

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

stopifnot(
    dir.exists(INPUT),
    all(file.exists(paste0(REF, c(".bed", ".bim", ".fam"))))
)

# ==================================================
# 1. Load recovered data
# ==================================================
dat6 <- readRDS(file.path(INPUT, "Original_6SNP_Harmonized.rds"))
exp7 <- readRDS(file.path(INPUT, "rs7033661_Exposure.rds"))
ids <- unique(dat6$id.outcome)
stopifnot(
length(ids) == 25,
nrow(dat6) == 150,
nrow(exp7) == 1
)
# ==================================================
# 2. Retrieve rs7033661 outcome associations
# ==================================================
cache <- file.path(INPUT, "rs7033661_Outcome_Associations.rds")
if (file.exists(cache)) {
outcome7 <- readRDS(cache)
} else {
outcome7 <- extract_outcome_data(
snps = "rs7033661",
outcomes = ids,
proxies = FALSE
)
stopifnot(is.data.frame(outcome7), nrow(outcome7) > 0)
saveRDS(outcome7, file.path(OUT, "rs7033661_Outcome_Associations.rds"))
}
cat("\n===== OUTCOME EXTRACTION =====\n")
cat("Associations retrieved:", nrow(outcome7), "\n")
cat("Unique outcomes:", length(unique(outcome7$id.outcome)), "\n")
print(setdiff(ids, outcome7$id.outcome))
stopifnot(
nrow(outcome7) == 25,
setequal(outcome7$id.outcome, ids),
all(outcome7$SNP == "rs7033661"),
!anyDuplicated(outcome7$id.outcome)
)
# ==================================================
# 3. Harmonize additional SNP
# ==================================================
harm7 <- harmonise_data(
exposure_dat = exp7,
outcome_dat = outcome7,
action = 2
)
harm7 <- harm7[harm7$mr_keep %in% TRUE, ]
stopifnot(
nrow(harm7) == 25,
setequal(harm7$id.outcome, ids),
!anyDuplicated(harm7$id.outcome)
)
dat7 <- as.data.frame(
rbindlist(
list(dat6, harm7),
use.names = TRUE,
fill = TRUE
)
)
stopifnot(
nrow(dat7) == 175,
all(table(dat7$id.outcome) == 7),
!anyDuplicated(dat7[c("SNP", "id.outcome")])
)
saveRDS(dat7, file.path(OUT, "Seven_SNP_Harmonized.rds"))
# ==================================================
# 4. Run six-SNP and seven-SNP IVW
# ==================================================
fit_ivw <- function(dat) {
do.call(rbind, lapply(split(dat, dat$id.outcome), function(d) {
fit <- TwoSampleMR::mr_ivw(
b_exp = d$beta.exposure,
b_out = d$beta.outcome,
se_exp = d$se.exposure,
se_out = d$se.outcome,
parameters = TwoSampleMR::default_parameters()
)
data.frame(
id.outcome = d$id.outcome[1],
outcome = d$outcome[1],
nsnp = nrow(d),
b = fit$b,
se = fit$se,
pval = fit$pval,
Q = fit$Q,
Q_pval = fit$Q_pval
)
}))
}
res6 <- fit_ivw(dat6)
res7 <- fit_ivw(dat7)
# ==================================================
# 5. Multiple-testing correction
# ==================================================
adjust_results <- function(d) {
d$FDR <- p.adjust(d$pval, method = "BH")
d$Bonferroni <- p.adjust(d$pval, method = "bonferroni")
d$Significance <- ifelse(
d$Bonferroni < 0.05, "Bonferroni",
ifelse(
d$FDR < 0.05, "FDR",
ifelse(d$pval < 0.05, "Nominal", "Not significant")
)
)
d
}
res6 <- adjust_results(res6)
res7 <- adjust_results(res7)
# ==================================================
# 6. Generate Supplementary Table S13
# ==================================================
comparison <- merge(
res6,
res7,
by = "id.outcome",
suffixes = c("_6SNP", "_7SNP")
)
stopifnot(nrow(comparison) == 25)
comparison$Percent_change_beta <- 100 *
(comparison$b_7SNP - comparison$b_6SNP) /
abs(comparison$b_6SNP)
comparison$Absolute_change_beta <-
abs(comparison$b_7SNP - comparison$b_6SNP)
comparison$Direction_consistent <-
sign(comparison$b_6SNP) == sign(comparison$b_7SNP)
comparison <- comparison[
order(comparison$pval_6SNP),
]
S13 <- data.frame(
Outcome_ID = comparison$id.outcome,
Outcome = comparison$outcome_6SNP,
Beta_6SNP = comparison$b_6SNP,
P_6SNP = comparison$pval_6SNP,
Significance_6SNP = comparison$Significance_6SNP,
nSNP_7SNP = comparison$nsnp_7SNP,
Beta_7SNP = comparison$b_7SNP,
SE_7SNP = comparison$se_7SNP,
P_7SNP = comparison$pval_7SNP,
Significance_7SNP = comparison$Significance_7SNP,
Percent_change_beta = comparison$Percent_change_beta
)
write.csv(
S13,
file.path(OUT, "IVW_7SNP_vs_6SNP.csv"),
row.names = FALSE
)
write.csv(
comparison,
file.path(OUT, "Seven_SNP_Full_Results.csv"),
row.names = FALSE
)
# ==================================================
# 7. Verify LD between the two chromosome 9 SNPs
# ==================================================

ld_out <- file.path(OUT, "rs7033661_LD_Check")
ld_log <- system2(
PLINK,
args = c(
"--bfile", shQuote(REF),
"--ld", "rs1588635", "rs7033661",
"--out", shQuote(ld_out)
),
stdout = TRUE,
stderr = TRUE
)
cat("\n===== LD CHECK =====\n")
cat(ld_log, sep = "\n")
# ==================================================
# 8. Final summary
# ==================================================
cat("\n===== SEVEN-SNP SENSITIVITY RESULTS =====\n")
print(S13, row.names = FALSE)
cat("\n===== SIGNIFICANCE COMPARISON =====\n")
print(table(
Six_SNP = comparison$Significance_6SNP,
Seven_SNP = comparison$Significance_7SNP
))
cat(
"\nConsistent effect directions:",
sum(comparison$Direction_consistent), "/25\n"
)
cat("\n===== ORIGINAL SEVEN FDR-SIGNIFICANT TRAITS =====\n")
print(
S13[S13$Significance_6SNP %in% c("Bonferroni", "FDR"), ],
row.names = FALSE
)
cat("\n===== ANALYSIS COMPLETE =====\n")
cat("Results saved in:", OUT, "\n")
