# Recovered from original R console transcript, 2026-08-01.
# Portability: output argument; explicit workspace objects instead of save.image.
# Not executed or R-parser validated in this environment.
###############################################################################
# REVERSE MR: HEMATOLOGICAL TRAITS -> FT3
# STAGE 1: EXTRACT AND CHECK BLOOD-TRAIT INSTRUMENTS
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript 01_extract_reverse_instruments.R <new_output_dir>")

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tibble)
})

###############################################################################
# 1. OUTPUT DIRECTORIES
###############################################################################

base_output_dir <- args[1]
if (dir.exists(base_output_dir) && length(list.files(base_output_dir, all.files = TRUE, no.. = TRUE))) stop("Output directory must be empty")

instrument_dir <- file.path(
  base_output_dir,
  "Instruments"
)

dir.create(
  instrument_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

###############################################################################
# 2. BLOOD-TRAIT EXPOSURES
###############################################################################

exposure_metadata <- tribble(
  ~id.exposure,          ~Exposure,
  "ebi-a-GCST004599",    "Mean platelet volume",
  "ebi-a-GCST004601",    "Red blood cell count",
  "ebi-a-GCST004602",    "Mean corpuscular volume",
  "ebi-a-GCST004603",    "Platelet count",
  "ebi-a-GCST004604",    "Hematocrit",
  "ebi-a-GCST004615",    "Hemoglobin concentration",
  "ebi-a-GCST004631",    "Basophil percentage of white cells"
)

print(exposure_metadata)

###############################################################################
# 3. HELPER FUNCTION FOR SAFE FILENAMES
###############################################################################

make_safe_name <- function(x) {
  
  x <- str_replace_all(
    x,
    "[^A-Za-z0-9]+",
    "_"
  )
  
  x <- str_replace_all(
    x,
    "^_+|_+$",
    ""
  )
  
  x
}

###############################################################################
# 4. FUNCTION TO EXTRACT AND CHECK ONE EXPOSURE
###############################################################################

extract_and_check_exposure <- function(
    gwas_id,
    exposure_name
) {
  
  cat("\n")
  cat("============================================================\n")
  cat("EXTRACTING:", exposure_name, "\n")
  cat("GWAS ID:", gwas_id, "\n")
  cat("============================================================\n")
  
  safe_name <- make_safe_name(exposure_name)
  
  ###########################################################################
  # Extract genome-wide significant, LD-independent instruments
  ###########################################################################
  
  exposure_dat <- TwoSampleMR::extract_instruments(
    outcomes = gwas_id,
    p1 = 5e-8,
    clump = TRUE,
    r2 = 0.001,
    kb = 10000
  )
  
  if (
    is.null(exposure_dat) ||
    nrow(exposure_dat) == 0
  ) {
    
    warning(
      paste0(
        "No instruments were extracted for ",
        exposure_name,
        " (",
        gwas_id,
        ")."
      )
    )
    
    return(
      list(
        data = tibble(),
        summary = tibble(
          id.exposure = gwas_id,
          Exposure = exposure_name,
          SNPs_extracted = 0,
          SNPs_valid = 0,
          Weak_SNPs = NA_integer_,
          Minimum_F = NA_real_,
          Median_F = NA_real_,
          Mean_F = NA_real_,
          Maximum_F = NA_real_
        )
      )
    )
  }
  
  ###########################################################################
  # Preserve the correct exposure label
  ###########################################################################
  
  exposure_dat$id.exposure <- gwas_id
  exposure_dat$exposure <- exposure_name
  
  ###########################################################################
  # Convert relevant columns to numeric
  ###########################################################################
  
  numeric_columns <- intersect(
    c(
      "beta.exposure",
      "se.exposure",
      "pval.exposure",
      "eaf.exposure",
      "samplesize.exposure"
    ),
    names(exposure_dat)
  )
  
  exposure_dat <- exposure_dat %>%
    mutate(
      across(
        all_of(numeric_columns),
        as.numeric
      )
    )
  
  ###########################################################################
  # Remove invalid rows
  ###########################################################################
  
  original_n <- nrow(exposure_dat)
  
  exposure_dat <- exposure_dat %>%
    filter(
      !is.na(SNP),
      SNP != "",
      !is.na(beta.exposure),
      !is.na(se.exposure),
      se.exposure > 0,
      !is.na(pval.exposure)
    ) %>%
    distinct(
      SNP,
      .keep_all = TRUE
    )
  
  valid_n <- nrow(exposure_dat)
  
  ###########################################################################
  # Recalculate F-statistics
  ###########################################################################
  
  exposure_dat <- exposure_dat %>%
    mutate(
      F_statistic = (
        beta.exposure /
          se.exposure
      )^2,
      
      Strong_instrument =
        F_statistic >= 10,
      
      Genome_wide_significant =
        pval.exposure < 5e-8
    )
  
  ###########################################################################
  # Instrument summary
  ###########################################################################
  
  exposure_summary <- exposure_dat %>%
    summarise(
      id.exposure = first(id.exposure),
      Exposure = first(exposure),
      SNPs_extracted = original_n,
      SNPs_valid = valid_n,
      Weak_SNPs = sum(
        F_statistic < 10,
        na.rm = TRUE
      ),
      Minimum_F = min(
        F_statistic,
        na.rm = TRUE
      ),
      Median_F = median(
        F_statistic,
        na.rm = TRUE
      ),
      Mean_F = mean(
        F_statistic,
        na.rm = TRUE
      ),
      Maximum_F = max(
        F_statistic,
        na.rm = TRUE
      ),
      Genome_wide_significant_SNPs = sum(
        Genome_wide_significant,
        na.rm = TRUE
      )
    )
  
  ###########################################################################
  # Save complete and strong-only instrument datasets
  ###########################################################################
  
  write.csv(
    exposure_dat,
    file.path(
      instrument_dir,
      paste0(
        safe_name,
        "_all_extracted_instruments.csv"
      )
    ),
    row.names = FALSE
  )
  
  strong_dat <- exposure_dat %>%
    filter(
      F_statistic >= 10
    )
  
  write.csv(
    strong_dat,
    file.path(
      instrument_dir,
      paste0(
        safe_name,
        "_strong_instruments.csv"
      )
    ),
    row.names = FALSE
  )
  
  saveRDS(
    strong_dat,
    file.path(
      instrument_dir,
      paste0(
        safe_name,
        "_strong_instruments.rds"
      )
    )
  )
  
  ###########################################################################
  # Console output
  ###########################################################################
  
  cat("\nInstrument summary:\n")
  
  print(
    as.data.frame(exposure_summary),
    row.names = FALSE
  )
  
  cat("\nFirst instruments:\n")
  
  print(
    exposure_dat %>%
      select(
        SNP,
        beta.exposure,
        se.exposure,
        pval.exposure,
        F_statistic
      ) %>%
      head(10)
  )
  
  list(
    data = strong_dat,
    summary = exposure_summary
  )
}

###############################################################################
# 5. RUN EXTRACTION FOR ALL SEVEN BLOOD TRAITS
###############################################################################

instrument_results <- map2(
  exposure_metadata$id.exposure,
  exposure_metadata$Exposure,
  extract_and_check_exposure
)

names(instrument_results) <- make_safe_name(
  exposure_metadata$Exposure
)

###############################################################################
# 6. COMBINE INSTRUMENT SUMMARIES
###############################################################################

instrument_summary <- bind_rows(
  map(
    instrument_results,
    "summary"
  )
)

instrument_summary <- instrument_summary %>%
  arrange(
    Exposure
  )

cat("\n")
cat("============================================================\n")
cat("OVERALL REVERSE-MR INSTRUMENT SUMMARY\n")
cat("============================================================\n")

print(
  as.data.frame(instrument_summary),
  row.names = FALSE
)

write.csv(
  instrument_summary,
  file.path(
    instrument_dir,
    "Reverse_MR_Blood_Trait_Instrument_Summary.csv"
  ),
  row.names = FALSE
)

###############################################################################
# 7. COMBINE ALL STRONG INSTRUMENTS
###############################################################################

all_strong_instruments <- bind_rows(
  map(
    instrument_results,
    "data"
  )
)

write.csv(
  all_strong_instruments,
  file.path(
    instrument_dir,
    "Reverse_MR_All_Blood_Trait_Strong_Instruments.csv"
  ),
  row.names = FALSE
)

###############################################################################
# 8. SAVE SNP UNION
###############################################################################

reverse_snp_union <- all_strong_instruments %>%
  distinct(
    SNP
  ) %>%
  arrange(
    SNP
  )

write.csv(
  reverse_snp_union,
  file.path(
    instrument_dir,
    "Reverse_MR_Blood_Trait_SNP_Union.csv"
  ),
  row.names = FALSE
)

###############################################################################
# 9. SAVE WORKSPACE
###############################################################################

save(
  instrument_results, instrument_summary, all_strong_instruments, reverse_snp_union, exposure_metadata,
  file = file.path(
    base_output_dir,
    "Reverse_MR_Stage1_Instruments_Workspace.RData"
  )
)

###############################################################################
# 10. COMPLETION MESSAGE
###############################################################################

cat("\n")
cat("============================================================\n")
cat("STAGE 1 COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")
cat("Output directory:\n")
cat(instrument_dir, "\n\n")

cat(
  "Blood traits processed:",
  nrow(instrument_summary),
  "\n"
)

cat(
  "Total strong instrument rows:",
  nrow(all_strong_instruments),
  "\n"
)

cat(
  "Total unique SNPs in the union:",
  nrow(reverse_snp_union),
  "\n"
)

cat("============================================================\n")
