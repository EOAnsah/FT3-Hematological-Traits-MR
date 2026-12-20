
import numpy as np

import os
import pandas as pd

from pathlib import Path

root = Path.cwd()

source = root / "04_Harmonization/Harmonized_Pairs"

out = root / "05_CAUSE_Inputs"

ref = root.parent / (
    "MVMR/04_joint_clumping/reference/EUR"
)

plink = Path(os.environ.get("PLINK_EXECUTABLE", "plink"))

seed = 2026
sample_size = 1000000
p_threshold = 0.001

# ==========================================
# 1. REFERENCE PANEL
# ==========================================

print("\n===== LD REFERENCE =====")

for suffix in [".bed", ".bim", ".fam"]:

    path = Path(str(ref) + suffix)

    assert path.exists(), path

    print(
        path.name,
        round(path.stat().st_size / 1024**2, 2),
        "MB"
    )

assert plink.exists(), plink

bim = pd.read_csv(
    str(ref) + ".bim",
    sep=r"\s+",
    header=None,
    names=[
        "CHR", "SNP", "CM",
        "BP", "REF_A1", "REF_A2"
    ],
    usecols=[
        "CHR", "SNP", "BP",
        "REF_A1", "REF_A2"
    ]
)

assert not bim["SNP"].duplicated().any()

print("Reference SNPs:", len(bim))

comp = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C"
}

summary = []

expected = {
    "Hb": 6411957,
    "Hct": 6412199,
    "RBC": 6412034
}

# ==========================================
# 2. PREPARE EACH PAIR
# ==========================================

for trait in ["Hb", "Hct", "RBC"]:

    pair = f"{trait}_FT3"

    print("\n" + "=" * 60)
    print(f"PREPARING {pair}")
    print("=" * 60, flush=True)

    path = source / f"{pair}.tsv.gz"

    pair_dir = out / pair

    pair_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    rng = np.random.default_rng(seed)

    selected_rows = np.sort(
        rng.choice(
            expected[trait],
            size=sample_size,
            replace=False
        )
    )

    nuisance = []

    candidates = {
        "blood": [],
        "FT3": []
    }

    offset = 0

    columns = [
        "SNP", "CHR", "BP", "A1", "A2",
        "BETA_blood", "SE_blood", "P_blood",
        "BETA_FT3", "SE_FT3", "P_FT3"
    ]

    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=columns,
        chunksize=500000
    ):

        n = len(chunk)

        # Random genome-wide nuisance sample

        left = np.searchsorted(
            selected_rows, offset
        )

        right = np.searchsorted(
            selected_rows, offset+n
        )

        positions = (
            selected_rows[left:right] - offset
        )

        nuisance.append(
            chunk.iloc[positions].copy()
        )

        # Exposure-associated variants for clumping

        for exposure in ["blood", "FT3"]:

            selected = chunk.loc[
                chunk[f"P_{exposure}"] < p_threshold
            ].copy()

            candidates[exposure].append(selected)

        offset += n

        print(
            f"Processed {offset:,} variants",
            flush=True
        )

    assert offset == expected[trait]

    nuisance = pd.concat(
        nuisance,
        ignore_index=True
    )

    assert len(nuisance) == sample_size
    assert not nuisance["SNP"].duplicated().any()

    nuisance.to_csv(
        pair_dir / "Nuisance_Sample.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip"
    )

    print(
        "\nNuisance sample:",
        len(nuisance)
    )

    # ======================================
    # 3. DIRECTION-SPECIFIC LD INPUTS
    # ======================================

    for exposure in ["blood", "FT3"]:

        d = pd.concat(
            candidates[exposure],
            ignore_index=True
        )

        direction = (
            f"{trait}_to_FT3"
            if exposure == "blood"
            else f"FT3_to_{trait}"
        )

        initial = len(d)

        m = d.merge(
            bim,
            on="SNP",
            suffixes=("", "_ref"),
            validate="one_to_one"
        )

        reference_match = len(m)

        position_ok = (
            (m["CHR"] == m["CHR_ref"])
            & (m["BP"] == m["BP_ref"])
        )

        m = m.loc[position_ok].copy()

        position_match = len(m)

        a1 = m["A1"]
        a2 = m["A2"]

        r1 = m["REF_A1"]
        r2 = m["REF_A2"]

        allele_ok = (
            ((a1 == r1) & (a2 == r2))
            | ((a1 == r2) & (a2 == r1))
            | (
                (a1 == r1.map(comp))
                & (a2 == r2.map(comp))
            )
            | (
                (a1 == r2.map(comp))
                & (a2 == r1.map(comp))
            )
        )

        m = m.loc[allele_ok].copy()

        m = m.sort_values(
            [f"P_{exposure}", "SNP"]
        )

        clump = m[[
            "SNP",
            f"P_{exposure}"
        ]].rename(
            columns={f"P_{exposure}": "P"}
        )

        clump.to_csv(
            out / "Clumping" /
            f"{direction}.txt",
            sep="\t",
            index=False
        )

        m[columns].to_csv(
            pair_dir /
            f"{direction}_Candidates.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip"
        )

        summary.append({
            "Direction": direction,
            "Exposure_P_below_0.001": initial,
            "Reference_rsID_match": reference_match,
            "Reference_coordinate_match": position_match,
            "Reference_allele_match": len(m),
            "Reference_coverage_percent":
                100 * len(m) / initial,
            "Nuisance_sample": sample_size
        })

        print(f"\n===== {direction} =====")

        print("Initial candidates:", initial)
        print("Reference rsID match:", reference_match)
        print("Coordinate match:", position_match)
        print("Allele match:", len(m))

        print(
            "Reference coverage:",
            round(100 * len(m) / initial, 3),
            "%"
        )

    del nuisance, candidates

# ==========================================
# 4. FINAL SUMMARY
# ==========================================

summary = pd.DataFrame(summary)

summary.to_csv(
    out / "Step05A_Input_Summary.csv",
    index=False
)

assert len(summary) == 6

print("\n" + "=" * 60)
print("FINAL CAUSE INPUT SUMMARY")
print("=" * 60)

print(summary.to_string(index=False))

print("\nSTEP 05A COMPLETED SUCCESSFULLY")

