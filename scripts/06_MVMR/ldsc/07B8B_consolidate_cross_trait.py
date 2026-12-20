
import os
import re
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import norm


# ============================================================
# 1. CONFIGURATION
# ============================================================

PROJECT = Path.cwd()

RG_DIR = PROJECT / "05_genetic_correlation"

RESULTS = PROJECT / "07_results"

COV_DIR = PROJECT / "06_sampling_covariance"

RESULTS.mkdir(exist_ok=True)

COV_DIR.mkdir(exist_ok=True)

TRAITS = ["FT3", "FT4", "TSH"]

PAIRS = [
    ("FT3", "FT4"),
    ("FT3", "TSH"),
    ("FT4", "TSH")
]

H2_FILE = (
    RESULTS /
    "01_LDSC_Univariate_Heritability.csv"
)

assert H2_FILE.exists(), H2_FILE

h2 = pd.read_csv(H2_FILE)

assert set(h2["Trait"]) == set(TRAITS)

h2 = h2.set_index("Trait")


# ============================================================
# 2. MULTIPLE TESTING CORRECTION
# ============================================================

def bh_adjust(p):

    p = np.asarray(p, dtype=float)

    n = len(p)

    order = np.argsort(p)

    ranked = p[order]

    adjusted = ranked * n / np.arange(1, n + 1)

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    adjusted = np.minimum(adjusted, 1.0)

    result = np.empty(n)

    result[order] = adjusted

    return result


# ============================================================
# 3. EXTRACT LDSC SUMMARY ROW
# ============================================================

def parse_summary(path):

    text = path.read_text()

    assert "Analysis finished" in text, (
        f"Incomplete regression: {path}"
    )

    lines = text.splitlines()

    summaries = []

    required = [
        "p1",
        "p2",
        "rg",
        "se",
        "z",
        "p",
        "h2_obs",
        "h2_obs_se",
        "h2_int",
        "h2_int_se",
        "gcov_int",
        "gcov_int_se"
    ]

    for i, line in enumerate(lines):

        fields = line.strip().split()

        if fields[:2] != ["p1", "p2"]:
            continue

        if not all(x in fields for x in required):
            continue

        for next_line in lines[i + 1:i + 5]:

            values = next_line.strip().split()

            if len(values) != len(fields):
                continue

            if not values[0].endswith(".sumstats.gz"):
                continue

            row = dict(zip(fields, values))

            for key in required[2:]:
                row[key] = float(row[key])

            summaries.append(row)

            break

    assert summaries, (
        f"No LDSC summary found: {path}"
    )

    # Some logs repeat the final summary.
    # Use the final complete summary.

    return summaries[-1]


# ============================================================
# 4. CONSOLIDATE PAIRWISE RESULTS
# ============================================================

rows = []

for trait1, trait2 in PAIRS:

    pair = f"{trait1}_{trait2}"

    logfile = RG_DIR / f"{pair}_rg.log"

    assert logfile.exists(), logfile

    result = parse_summary(logfile)

    observed_trait1 = Path(
        result["p1"]
    ).name.replace(".sumstats.gz", "")

    observed_trait2 = Path(
        result["p2"]
    ).name.replace(".sumstats.gz", "")

    assert observed_trait1 == trait1

    assert observed_trait2 == trait2

    rg = result["rg"]

    rg_se = result["se"]

    intercept = result["gcov_int"]

    intercept_se = result["gcov_int_se"]

    assert np.isfinite(intercept)

    assert np.isfinite(intercept_se)

    assert intercept_se > 0

    intercept_z = intercept / intercept_se

    intercept_p = 2 * norm.sf(
        abs(intercept_z)
    )

    h2_z1 = float(
        h2.loc[trait1, "h2_Z"]
    )

    h2_z2 = float(
        h2.loc[trait2, "h2_Z"]
    )

    row = {

        "Pair": pair,

        "Trait1": trait1,

        "Trait2": trait2,

        "Genetic_Correlation": rg,

        "Genetic_Correlation_SE": rg_se,

        "Genetic_Correlation_Z": result["z"],

        "Genetic_Correlation_P": result["p"],

        "Genetic_Correlation_CI_lower":
            rg - 1.96 * rg_se,

        "Genetic_Correlation_CI_upper":
            rg + 1.96 * rg_se,

        "CrossTrait_Intercept": intercept,

        "CrossTrait_Intercept_SE": intercept_se,

        "CrossTrait_Intercept_Z": intercept_z,

        "CrossTrait_Intercept_P": intercept_p,

        "CrossTrait_Intercept_CI_lower":
            intercept - 1.96 * intercept_se,

        "CrossTrait_Intercept_CI_upper":
            intercept + 1.96 * intercept_se,

        "Trait1_Univariate_h2_Z": h2_z1,

        "Trait2_Univariate_h2_Z": h2_z2,

        "Both_h2_Z_ge_4":
            bool(h2_z1 >= 4 and h2_z2 >= 4),

        "Pairwise_Trait2_h2": result["h2_obs"],

        "Pairwise_Trait2_h2_SE": result["h2_obs_se"],

        "Pairwise_Trait2_h2_Intercept":
            result["h2_int"],

        "Pairwise_Trait2_h2_Intercept_SE":
            result["h2_int_se"],

        "Logfile": str(logfile)
    }

    rows.append(row)

results = pd.DataFrame(rows)

assert len(results) == 3


# ============================================================
# 5. MULTIPLE TESTING CORRECTION
# ============================================================

for column in [
    "Genetic_Correlation_P",
    "CrossTrait_Intercept_P"
]:

    values = results[column].to_numpy(
        dtype=float
    )

    valid = np.isfinite(values)

    adjusted = np.full(
        len(values),
        np.nan
    )

    adjusted[valid] = bh_adjust(
        values[valid]
    )

    results[column + "_FDR"] = adjusted

    results[column + "_Bonferroni"] = np.minimum(
        values * len(PAIRS),
        1.0
    )


# ============================================================
# 6. GENETIC CORRELATION MATRIX
# ============================================================

genetic_R = pd.DataFrame(

    np.eye(len(TRAITS)),

    index=TRAITS,

    columns=TRAITS
)

genetic_SE = pd.DataFrame(

    np.zeros((3, 3)),

    index=TRAITS,

    columns=TRAITS
)

for _, row in results.iterrows():

    a = row["Trait1"]

    b = row["Trait2"]

    genetic_R.loc[a, b] = (
        row["Genetic_Correlation"]
    )

    genetic_R.loc[b, a] = (
        row["Genetic_Correlation"]
    )

    genetic_SE.loc[a, b] = (
        row["Genetic_Correlation_SE"]
    )

    genetic_SE.loc[b, a] = (
        row["Genetic_Correlation_SE"]
    )


# ============================================================
# 7. PROVISIONAL SAMPLING ERROR CORRELATION
# ============================================================

sampling_R = pd.DataFrame(

    np.eye(len(TRAITS)),

    index=TRAITS,

    columns=TRAITS
)

sampling_SE = pd.DataFrame(

    np.zeros((3, 3)),

    index=TRAITS,

    columns=TRAITS
)

for _, row in results.iterrows():

    a = row["Trait1"]

    b = row["Trait2"]

    sampling_R.loc[a, b] = (
        row["CrossTrait_Intercept"]
    )

    sampling_R.loc[b, a] = (
        row["CrossTrait_Intercept"]
    )

    sampling_SE.loc[a, b] = (
        row["CrossTrait_Intercept_SE"]
    )

    sampling_SE.loc[b, a] = (
        row["CrossTrait_Intercept_SE"]
    )


# ============================================================
# 8. MATRIX DIAGNOSTICS
# ============================================================

def matrix_diagnostics(matrix):

    values = matrix.to_numpy(
        dtype=float
    )

    finite = bool(
        np.isfinite(values).all()
    )

    symmetric = bool(
        np.allclose(
            values,
            values.T,
            equal_nan=True
        )
    )

    diagonal_one = bool(
        np.allclose(
            np.diag(values),
            1.0
        )
    )

    bounded = bool(
        finite and
        np.all(np.abs(values) <= 1)
    )

    if finite and symmetric:

        eigenvalues = np.linalg.eigvalsh(
            values
        )

        minimum_eigenvalue = float(
            eigenvalues.min()
        )

        psd = bool(
            minimum_eigenvalue >= -1e-10
        )

        pd_matrix = bool(
            minimum_eigenvalue > 1e-10
        )

        determinant = float(
            np.linalg.det(values)
        )

        eigenvalues = eigenvalues.tolist()

    else:

        eigenvalues = None

        minimum_eigenvalue = None

        psd = False

        pd_matrix = False

        determinant = None

    return {

        "finite": finite,

        "symmetric": symmetric,

        "unit_diagonal": diagonal_one,

        "correlations_bounded": bounded,

        "eigenvalues": eigenvalues,

        "minimum_eigenvalue":
            minimum_eigenvalue,

        "positive_semidefinite": psd,

        "positive_definite": pd_matrix,

        "determinant": determinant
    }


genetic_qc = matrix_diagnostics(
    genetic_R
)

sampling_qc = matrix_diagnostics(
    sampling_R
)


# ============================================================
# 9. VALIDATION
# ============================================================

validation = {

    "three_pairwise_results":
        len(results) == 3,

    "three_unique_pairs":
        results["Pair"].nunique() == 3,

    "intercepts_finite":
        bool(
            np.isfinite(
                results["CrossTrait_Intercept"]
            ).all()
        ),

    "intercept_SE_positive":
        bool(
            (
                results["CrossTrait_Intercept_SE"] > 0
            ).all()
        ),

    "sampling_matrix_symmetric":
        sampling_qc["symmetric"],

    "sampling_matrix_unit_diagonal":
        sampling_qc["unit_diagonal"],

    "sampling_correlations_bounded":
        sampling_qc["correlations_bounded"],

    "sampling_matrix_positive_definite":
        sampling_qc["positive_definite"],

    "sampling_matrix_positive_semidefinite":
        sampling_qc["positive_semidefinite"]
}

validation["validation"] = (

    "PASS"

    if all(validation.values())

    else "REVIEW_REQUIRED"
)


# ============================================================
# 10. SAVE OUTPUTS
# ============================================================

results.to_csv(

    RESULTS /
    "03_LDSC_Pairwise_Genetic_Correlation.csv",

    index=False
)

genetic_R.to_csv(

    RESULTS /
    "04_Genetic_Correlation_Matrix.csv"
)

genetic_SE.to_csv(

    RESULTS /
    "05_Genetic_Correlation_SE_Matrix.csv"
)

sampling_R.to_csv(

    COV_DIR /
    "01_LDSC_Sampling_Error_Correlation_Matrix.csv"
)

sampling_SE.to_csv(

    COV_DIR /
    "02_LDSC_Sampling_Error_Correlation_SE.csv"
)

metadata = {

    "traits": TRAITS,

    "genetic_correlation_diagnostics":
        genetic_qc,

    "sampling_correlation_diagnostics":
        sampling_qc,

    "sampling_correlation_source":
        "Unconstrained cross-trait LDSC intercepts",

    "diagonal_assumption": 1.0,

    "participant_overlap_verified": False,

    "sampling_correlation_is_approximation": True,

    "matrix_adjustment_performed": False,

    "snp_specific_covariance_constructed": False,

    "validation": validation
}

with open(

    COV_DIR /
    "03_LDSC_Correlation_Matrix_Diagnostics.json",

    "w"

) as handle:

    json.dump(
        metadata,
        handle,
        indent=4
    )

with open(

    RESULTS /
    "06_CrossTrait_Validation.json",

    "w"

) as handle:

    json.dump(
        validation,
        handle,
        indent=4
    )


# ============================================================
# 11. DISPLAY RESULTS
# ============================================================

print("\n===== UNIVARIATE HERITABILITY =====")

print(

    h2[[
        "h2",
        "h2_SE",
        "h2_Z"
    ]].to_string()
)

print("\n===== GENETIC CORRELATION RESULTS =====")

print(

    results[[
        "Pair",
        "Genetic_Correlation",
        "Genetic_Correlation_SE",
        "Genetic_Correlation_P",
        "Genetic_Correlation_P_FDR",
        "Genetic_Correlation_P_Bonferroni",
        "Both_h2_Z_ge_4"
    ]].to_string(index=False)
)

print("\n===== CROSS-TRAIT INTERCEPT RESULTS =====")

print(

    results[[
        "Pair",
        "CrossTrait_Intercept",
        "CrossTrait_Intercept_SE",
        "CrossTrait_Intercept_Z",
        "CrossTrait_Intercept_P",
        "CrossTrait_Intercept_P_FDR"
    ]].to_string(index=False)
)

print("\n===== GENETIC CORRELATION MATRIX =====")

print(genetic_R.round(6))

print("\n===== SAMPLING ERROR CORRELATION MATRIX =====")

print(sampling_R.round(6))

print("\n===== SAMPLING CORRELATION SE MATRIX =====")

print(sampling_SE.round(6))

print("\n===== GENETIC MATRIX DIAGNOSTICS =====")

print(json.dumps(genetic_qc, indent=4))

print("\n===== SAMPLING MATRIX DIAGNOSTICS =====")

print(json.dumps(sampling_qc, indent=4))

print("\n===== FINAL VALIDATION =====")

print(json.dumps(validation, indent=4))

if validation["validation"] != "PASS":

    raise RuntimeError(

        "Sampling correlation matrix requires review. "
        "Raw results saved without matrix adjustment."
    )

print("\n===== STEP 07B.8B COMPLETE =====")

