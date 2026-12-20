
import json
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path.cwd()

COV = PROJECT / "06_sampling_covariance"
RESULTS = PROJECT / "07_results"
SCENARIOS = COV / "scenarios"

SCENARIOS.mkdir(parents=True, exist_ok=True)

TRAITS = ["FT3", "FT4", "TSH"]

PAIRS = [
    ("FT3", "FT4"),
    ("FT3", "TSH"),
    ("FT4", "TSH")
]

PAIR_NAMES = [
    f"{a}_{b}" for a, b in PAIRS
]

MAX_N = {
    "FT3": 59061,
    "FT4": 119120,
    "TSH": 271040
}

# ============================================================
# 1. LOAD PREVIOUSLY VALIDATED RESULTS
# ============================================================

previous = json.loads(
    (
        RESULTS /
        "06_CrossTrait_Validation.json"
    ).read_text()
)

assert previous["validation"] == "PASS"

pairwise = pd.read_csv(
    RESULTS /
    "03_LDSC_Pairwise_Genetic_Correlation.csv"
).set_index("Pair").loc[PAIR_NAMES]

R = pd.read_csv(
    COV /
    "01_LDSC_Sampling_Error_Correlation_Matrix.csv",
    index_col=0
).loc[TRAITS, TRAITS]

R_SE = pd.read_csv(
    COV /
    "02_LDSC_Sampling_Error_Correlation_SE.csv",
    index_col=0
).loc[TRAITS, TRAITS]

point = pairwise[
    "CrossTrait_Intercept"
].to_numpy(dtype=float)

se = pairwise[
    "CrossTrait_Intercept_SE"
].to_numpy(dtype=float)

lower = point - 1.96 * se
upper = point + 1.96 * se

assert np.isfinite(point).all()
assert np.isfinite(se).all()
assert (se > 0).all()

for i, (a, b) in enumerate(PAIRS):

    assert np.isclose(
        R.loc[a, b],
        point[i]
    )

    assert np.isclose(
        R_SE.loc[a, b],
        se[i]
    )

print("\n===== ORIGINAL LDSC MATRIX =====")
print(R)

# ============================================================
# 2. CONSTRUCT SENSITIVITY SCENARIOS
# ============================================================

scenarios = {

    "Zero": np.zeros(3),

    "LDSC_50pct": 0.5 * point,

    "LDSC_Primary": point.copy(),

    "LDSC_150pct": 1.5 * point
}

for combination in itertools.product(
    ["L", "U"],
    repeat=3
):

    name = "CI_" + "".join(combination)

    scenarios[name] = np.array([

        lower[i] if endpoint == "L"
        else upper[i]

        for i, endpoint in enumerate(combination)
    ])

assert len(scenarios) == 12

assert len({
    tuple(values)
    for values in scenarios.values()
}) == 12

# ============================================================
# 3. THEORETICAL OVERLAP BOUNDS
# ============================================================

bounds = []

for i, (a, b) in enumerate(PAIRS):

    n1 = float(MAX_N[a])
    n2 = float(MAX_N[b])

    scaling = min(n1, n2) / np.sqrt(n1 * n2)

    bounds.append({

        "Pair": f"{a}_{b}",

        "Trait1_Maximum_N": int(n1),

        "Trait2_Maximum_N": int(n2),

        "Maximum_Theoretical_Overlap":
            int(min(n1, n2)),

        "Maximum_Overlap_Scaling": scaling,

        "LDSC_Intercept": point[i],

        "Absolute_Intercept": abs(point[i]),

        "Within_MaxN_Overlap_Bound":
            bool(abs(point[i]) <= scaling),

        "Participant_Overlap_Verified": False
    })

bounds = pd.DataFrame(bounds)

bounds.to_csv(
    COV / "04_Theoretical_Overlap_Bounds.csv",
    index=False
)

# ============================================================
# 4. BUILD AND VALIDATE MATRICES
# ============================================================

def make_matrix(values):

    matrix = pd.DataFrame(
        np.eye(3),
        index=TRAITS,
        columns=TRAITS
    )

    for value, (a, b) in zip(values, PAIRS):

        matrix.loc[a, b] = value
        matrix.loc[b, a] = value

    return matrix


diagnostics = []
long_rows = []
submatrix_checks = 0

for name, correlations in scenarios.items():

    matrix = make_matrix(correlations)

    values = matrix.to_numpy(dtype=float)

    finite = bool(
        np.isfinite(values).all()
    )

    symmetric = bool(
        np.allclose(values, values.T)
    )

    unit_diagonal = bool(
        np.allclose(np.diag(values), 1)
    )

    bounded = bool(
        (np.abs(values) <= 1).all()
    )

    eigenvalues = np.linalg.eigvalsh(values)

    min_eigen = float(eigenvalues.min())
    max_eigen = float(eigenvalues.max())

    positive_definite = bool(
        min_eigen > 1e-10
    )

    positive_semidefinite = bool(
        min_eigen >= -1e-10
    )

    determinant = float(
        np.linalg.det(values)
    )

    condition_number = float(
        np.linalg.cond(values)
    )

    overlap_compatible = bool(

        np.all(

            np.abs(correlations) <=

            bounds[
                "Maximum_Overlap_Scaling"
            ].to_numpy()
        )
    )

    passed = all([

        finite,
        symmetric,
        unit_diagonal,
        bounded,
        positive_definite,
        positive_semidefinite
    ])

    for a, b in PAIRS:

        submatrix = matrix.loc[
            [a, b],
            [a, b]
        ].to_numpy()

        assert (
            np.linalg.eigvalsh(
                submatrix
            ).min() > 0
        )

        submatrix_checks += 1

    if name == "Zero":

        description = "Zero covariance"

    elif name == "LDSC_Primary":

        description = "Estimated LDSC intercepts"

    elif name == "LDSC_50pct":

        description = "Half LDSC intercepts"

    elif name == "LDSC_150pct":

        description = "1.5 times LDSC intercepts"

    else:

        description = "Marginal CI endpoint combination"

    diagnostics.append({

        "Scenario": name,

        "Description": description,

        "FT3_FT4": matrix.loc["FT3", "FT4"],

        "FT3_TSH": matrix.loc["FT3", "TSH"],

        "FT4_TSH": matrix.loc["FT4", "TSH"],

        "Finite": finite,

        "Symmetric": symmetric,

        "Unit_Diagonal": unit_diagonal,

        "Bounded": bounded,

        "Minimum_Eigenvalue": min_eigen,

        "Maximum_Eigenvalue": max_eigen,

        "Determinant": determinant,

        "Condition_Number": condition_number,

        "Positive_Definite": positive_definite,

        "Positive_Semidefinite":
            positive_semidefinite,

        "Within_MaxN_Overlap_Bounds":
            overlap_compatible,

        "Passed": passed
    })

    matrix.to_csv(
        SCENARIOS /
        f"{name}_Correlation_Matrix.csv"
    )

    for a in TRAITS:

        for b in TRAITS:

            long_rows.append({

                "Scenario": name,

                "Exposure1": a,

                "Exposure2": b,

                "Correlation": matrix.loc[a, b]
            })

diagnostics = pd.DataFrame(diagnostics)

long_table = pd.DataFrame(long_rows)

# ============================================================
# 5. CONSOLIDATE RESULTS
# ============================================================

diagnostics.to_csv(
    COV / "05_Sampling_Correlation_Scenarios.csv",
    index=False
)

long_table.to_csv(
    COV / "06_Sampling_Correlation_Scenarios_Long.csv",
    index=False
)

ci_table = pd.DataFrame({

    "Pair": PAIR_NAMES,

    "Intercept": point,

    "SE": se,

    "CI_Lower": lower,

    "CI_Upper": upper
})

ci_table.to_csv(
    COV / "07_Intercept_Confidence_Intervals.csv",
    index=False
)

# ============================================================
# 6. FINAL VALIDATION
# ============================================================

primary = make_matrix(
    scenarios["LDSC_Primary"]
)

zero = make_matrix(
    scenarios["Zero"]
)

validation = {

    "previous_cross_trait_validation":
        previous["validation"] == "PASS",

    "twelve_unique_scenarios":
        len(scenarios) == 12,

    "primary_matches_LDSC":
        bool(np.allclose(primary, R)),

    "zero_matches_identity":
        bool(np.allclose(zero, np.eye(3))),

    "all_scenarios_finite":
        bool(diagnostics["Finite"].all()),

    "all_scenarios_symmetric":
        bool(diagnostics["Symmetric"].all()),

    "all_scenarios_unit_diagonal":
        bool(diagnostics["Unit_Diagonal"].all()),

    "all_scenarios_bounded":
        bool(diagnostics["Bounded"].all()),

    "all_scenarios_positive_definite":
        bool(diagnostics["Positive_Definite"].all()),

    "all_scenarios_positive_semidefinite":
        bool(diagnostics["Positive_Semidefinite"].all()),

    "all_36_submatrices_valid":
        submatrix_checks == 36,

    "long_table_complete":
        len(long_table) == 108,

    "no_duplicate_long_rows":
        not bool(
            long_table.duplicated(
                subset=[
                    "Scenario",
                    "Exposure1",
                    "Exposure2"
                ]
            ).any()
        ),

    "all_scenarios_passed":
        bool(diagnostics["Passed"].all())
}

validation["validation"] = (

    "PASS"
    if all(validation.values())
    else "REVIEW_REQUIRED"
)

metadata = {

    "primary_scenario": "LDSC_Primary",

    "reference_scenario": "Zero",

    "scenario_count": len(scenarios),

    "sampling_correlation_source":
        "Unconstrained cross-trait LDSC intercepts",

    "diagonal_assumption": 1.0,

    "participant_overlap_verified": False,

    "sampling_correlation_is_approximation": True,

    "shared_confounding_excluded": False,

    "additional_overlap_scaling_applied": False,

    "matrix_regularization_performed": False,

    "CI_scenarios_are_joint_confidence_region": False,

    "snp_specific_covariance_constructed": False,

    "snp_specific_covariance_formula":
        "diag(SE_j) @ R @ diag(SE_j)",

    "validation": validation
}

with open(

    COV /
    "08_Sampling_Correlation_Final_Validation.json",

    "w"

) as handle:

    json.dump(metadata, handle, indent=4)

print("\n===== INTERCEPT CONFIDENCE INTERVALS =====")

print(ci_table.to_string(index=False))

print("\n===== ALL COVARIANCE SCENARIOS =====")

print(

    diagnostics[[
        "Scenario",
        "FT3_FT4",
        "FT3_TSH",
        "FT4_TSH",
        "Minimum_Eigenvalue",
        "Condition_Number",
        "Passed"
    ]].to_string(index=False)
)

print("\n===== FINAL VALIDATION =====")

print(json.dumps(validation, indent=4))

assert validation["validation"] == "PASS"

print("\nScenarios generated:", len(scenarios))

print("Scenarios passed:", diagnostics["Passed"].sum())

print("Submatrix checks:", submatrix_checks)

print("Long-format rows:", len(long_table))

print(
    "Minimum eigenvalue:",
    diagnostics["Minimum_Eigenvalue"].min()
)

print("\n===== STEP 07B.9 COMPLETE =====")

