# FT3 and Hematological Traits: Mendelian Randomization

## Overview

This repository accompanies a genetic epidemiological study
investigating the relationships between circulating free
triiodothyronine (FT3) and hematological traits using
bidirectional and multivariable Mendelian randomization (MR).

The study integrates genome-wide association study (GWAS)
summary statistics with complementary causal inference
methods to investigate erythrocyte, platelet and leukocyte
phenotypes.

## Analytical framework

The study comprises:

1. Forward MR of FT3 on 25 hematological traits.
2. Reverse MR of seven prioritized hematological traits on FT3.
3. Steiger filtering and locus-exclusion sensitivity analyses.
4. Causal Analysis Using Summary Effect Estimates (CAUSE).
5. Multivariable MR incorporating FT3, FT4 and TSH.
6. Covariance-informed random-effects Q-minimization.
7. Common-instrument and influential-SNP sensitivity analyses.
8. Alternative seven-SNP FT3 instrument sensitivity analysis.

## Repository structure

| Directory | Description |
|---|---|
| scripts/02_forward_MR | Forward MR and MR-PRESSO |
| scripts/03_reverse_MR | Reverse instrument extraction and MR |
| scripts/04_reverse_locus_exclusion | Locus-exclusion MR |
| scripts/05_CAUSE | GWAS processing, CAUSE and results export |
| scripts/06_MVMR | MVMR results export and Q-minimization |
| scripts/06_MVMR/ldsc | Sampling covariance processing |
| scripts/07_seven_SNP_sensitivity | Alternative instrument analysis |
| scripts/08_figures_and_tables | Figure generation |
| scripts/validation | Original validation utilities |
| documentation | Provenance and validation documentation |

## Data availability

The study uses publicly accessible GWAS summary statistics
and European-ancestry linkage disequilibrium reference data.

Principal data sources include:

- ThyroidOmics Consortium:
  https://thyroidomics.com/
- IEU OpenGWAS:
  https://opengwas.io/
- Wellcome Sanger Institute hematological trait summary statistics:
  https://ftp.sanger.ac.uk/pub/project/humgen/summary_statistics/human/2017-12-12/hematological_traits/
- 1000 Genomes Project:
  https://www.internationalgenome.org/

Dataset identifiers, sample sizes and study-specific
information are documented separately.

Raw GWAS summary statistics, authentication credentials,
complete R workspaces and local analytical checkpoints
are not distributed through this repository.

Access to external datasets remains subject to the
respective providers' terms and conditions.

## Software environment

The original analyses used the following principal software:

| Software | Version |
|---|---|
| R | 4.4.0 |
| TwoSampleMR | 0.7.9 |
| ieugwasr | 1.1.0 |
| MRPRESSO | 1.0 |
| MVMR | 0.4.4 |
| MendelianRandomization | 0.10.0 |
| CAUSE | 1.2.0.335 |
| loo | 2.8.0 |
| data.table | 1.18.2.1 |
| PLINK | 1.90b6.21 |
| Python (LDSC environment) | 3.9.23 |
| NumPy (LDSC environment) | 1.23.5 |
| pandas (LDSC environment) | 1.5.3 |
| SciPy (LDSC environment) | 1.10.1 |

The CAUSE installation used GitHub commit 6257e6c.

These versions describe the original analytical environment
and do not constitute a fully resolved dependency lockfile.

## Configuration

Selected scripts support configurable environment variables:

```bash
export FT3_RESULTS_DIR="/path/to/FT3/results"
export PLINK_EXECUTABLE="/path/to/plink"
export FT3_FONT_DIR="/path/to/fonts"
```

Users must obtain the required GWAS datasets, LD reference
files and software dependencies independently.

Individual scripts may require additional input paths
and archived analytical objects.

## Code provenance and reproducibility

This repository contains original production scripts,
scripts recovered from original analytical command histories,
reconstructed analytical scripts and checkpoint-export utilities.

Recovered scripts may include syntax repairs and portability
adjustments. Reconstructed scripts are not represented as
verbatim copies of the original production code.

All 26 R and Python scripts passed static syntax validation.

Selected forward MR estimates and sensitivity statistics
were compared against archived results. Stochastic sensitivity
methods were not reproduced exactly in all cases.

The original random-effects Q-minimization core was recovered
from the Step16C analytical command history. Its mathematical
expressions and optimization settings were retained, with
missing closing parentheses restored.

The complete original end-to-end analytical pipeline has
not been recovered or independently rerun.

In particular, checkpoint-export utilities require existing
analytical checkpoints and do not independently reproduce
the underlying statistical analyses.

The complete primary MVMR estimation workflow, full
Q-minimization jackknife implementation and some upstream
instrument preparation and annotation scripts are not
included in the recovered code collection.

Syntax validation should not be interpreted as confirmation
of complete numerical reproducibility or runtime compatibility.

## Citation

Citation information will be provided with the associated
manuscript and versioned archival release.

## Contact

Emmanuel Owusu Ansah

Questions concerning the study, analytical implementation
or repository may be submitted through GitHub Issues.

## License

The original code distributed in this repository is licensed
under the MIT License. Third-party software, GWAS summary
statistics and reference datasets remain subject to their
respective licenses and access conditions.
