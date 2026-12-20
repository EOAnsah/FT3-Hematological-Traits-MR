
import gzip
import numpy as np
import pandas as pd

from pathlib import Path
from collections import Counter

root = Path.cwd()

source = root / "04_Harmonization/Chromosome_Data"
out = root / "04_Harmonization/Harmonized_Pairs"

traits = ["FT3", "Hb", "Hct", "RBC"]

comp = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C"
}

columns = [
    "SNP", "CHR", "BP",
    "A1", "A2", "BETA",
    "SE", "P", "EAF", "MAF", "N"
]

# ==========================================
# 1. IDENTIFY GENOME-WIDE DUPLICATE rsIDs
# ==========================================

duplicates = {}

print("\n===== DUPLICATE rsID SCREENING =====")

for trait in traits:

    ids = []

    for chrom in range(1, 23):

        path = source / trait / f"chr{chrom:02d}.tsv.gz"

        d = pd.read_csv(
            path,
            sep="\t",
            usecols=["SNP"],
            dtype={"SNP": str}
        )

        valid = d["SNP"].str.fullmatch(
            r"rs[0-9]+",
            na=False
        )

        ids.append(
            d.loc[valid, "SNP"]
            .str[2:]
            .astype("int64")
            .to_numpy()
        )

    all_ids = np.concatenate(ids)

    unique_ids, counts = np.unique(
        all_ids,
        return_counts=True
    )

    duplicates[trait] = {
        f"rs{x}"
        for x in unique_ids[counts > 1]
    }

    print(
        f"{trait}: "
        f"{len(duplicates[trait]):,} "
        f"duplicated rsIDs",
        flush=True
    )

    del ids, all_ids, unique_ids, counts

# ==========================================
# 2. CHROMOSOME-LEVEL QC
# ==========================================

def load_data(trait, chrom):

    path = source / trait / f"chr{chrom:02d}.tsv.gz"

    d = pd.read_csv(
        path,
        sep="\t",
        usecols=columns,
        dtype={
            "SNP": str,
            "A1": str,
            "A2": str
        }
    )

    qc = Counter()
    qc["Input"] = len(d)

    d["A1"] = d["A1"].str.upper()
    d["A2"] = d["A2"].str.upper()

    valid = (
        d["SNP"].str.fullmatch(
            r"rs[0-9]+", na=False
        )
        & d["A1"].isin(comp)
        & d["A2"].isin(comp)
        & (d["A1"] != d["A2"])
        & (d["CHR"] == chrom)
        & (d["BP"] > 0)
    )

    qc["Invalid_variant"] = int((~valid).sum())
    d = d.loc[valid].copy()

    numeric = [
        "BETA", "SE", "P",
        "EAF", "MAF", "N"
    ]

    for col in numeric:
        d[col] = pd.to_numeric(
            d[col],
            errors="coerce"
        )

    valid = (
        np.isfinite(d[numeric]).all(axis=1)
        & (d["SE"] > 0)
        & d["P"].between(0, 1)
        & (d["EAF"] > 0)
        & (d["EAF"] < 1)
        & d["MAF"].between(0.01, 0.5)
        & (d["N"] > 0)
    )

    qc["Invalid_statistics"] = int((~valid).sum())
    d = d.loc[valid].copy()

    duplicate = d["SNP"].isin(
        duplicates[trait]
    )

    qc["Duplicate_rsID"] = int(duplicate.sum())
    d = d.loc[~duplicate].copy()

    palindrome = (
        d["A1"].map(comp) == d["A2"]
    )

    qc["Palindromic"] = int(palindrome.sum())
    d = d.loc[~palindrome].copy()

    d["P"] = d["P"].clip(lower=1e-300)

    qc["Retained"] = len(d)

    assert not d["SNP"].duplicated().any()

    return d, qc

# ==========================================
# 3. PAIRWISE HARMONIZATION
# ==========================================

summary = []
input_qc = []

for trait in ["Hb", "Hct", "RBC"]:

    print("\n" + "=" * 60)
    print(f"HARMONIZING: {trait} - FT3")
    print("=" * 60, flush=True)

    destination = out / f"{trait}_FT3.tsv.gz"

    temporary = out / f"{trait}_FT3.tsv.gz.part"

    total = Counter()

    with gzip.open(
        temporary,
        "wt",
        compresslevel=3
    ) as fout:

        for chrom in range(1, 23):

            blood, qc_b = load_data(
                trait, chrom
            )

            ft3, qc_f = load_data(
                "FT3", chrom
            )

            for name, qc in [
                (trait, qc_b),
                ("FT3", qc_f)
            ]:

                input_qc.append({
                    "Pair": f"{trait}_FT3",
                    "Trait": name,
                    "Chromosome": chrom,
                    **dict(qc)
                })

            qc = Counter()

            qc["Blood_QC"] = len(blood)
            qc["FT3_QC"] = len(ft3)

            m = blood.merge(
                ft3,
                on="SNP",
                suffixes=("_blood", "_FT3"),
                validate="one_to_one"
            )

            qc["Shared_rsID"] = len(m)

            # Verify genomic coordinates

            position_match = (
                (m["CHR_blood"] == m["CHR_FT3"])
                & (m["BP_blood"] == m["BP_FT3"])
            )

            qc["Coordinate_mismatch"] = int(
                (~position_match).sum()
            )

            m = m.loc[position_match].copy()

            # Allele orientation

            b1 = m["A1_blood"]
            b2 = m["A2_blood"]

            f1 = m["A1_FT3"]
            f2 = m["A2_FT3"]

            direct = (
                (b1 == f1) & (b2 == f2)
            )

            swapped = (
                (b1 == f2) & (b2 == f1)
            )

            complement = (
                (b1 == f1.map(comp))
                & (b2 == f2.map(comp))
            )

            complement_swapped = (
                (b1 == f2.map(comp))
                & (b2 == f1.map(comp))
            )

            compatible = (
                direct
                | swapped
                | complement
                | complement_swapped
            )

            qc["Allele_mismatch"] = int(
                (~compatible).sum()
            )

            m["Alignment"] = np.select(
                [
                    direct,
                    swapped,
                    complement,
                    complement_swapped
                ],
                [
                    "Direct",
                    "Swapped",
                    "Complement",
                    "Complement_swapped"
                ],
                default="Mismatch"
            )

            m = m.loc[compatible].copy()

            flip = m["Alignment"].isin([
                "Swapped",
                "Complement_swapped"
            ])

            m.loc[flip, "BETA_FT3"] *= -1

            m.loc[flip, "EAF_FT3"] = (
                1 - m.loc[flip, "EAF_FT3"]
            )

            # Screen extreme allele-frequency differences

            m["EAF_difference"] = (
                m["EAF_blood"] - m["EAF_FT3"]
            ).abs()

            frequency_ok = (
                m["EAF_difference"] <= 0.20
            )

            qc["EAF_mismatch"] = int(
                (~frequency_ok).sum()
            )

            m = m.loc[frequency_ok].copy()

            for mode in [
                "Direct",
                "Swapped",
                "Complement",
                "Complement_swapped"
            ]:

                qc[mode] = int(
                    (m["Alignment"] == mode).sum()
                )

            # ======================================
            # 4. SAVE ALIGNED SUMMARY STATISTICS
            # ======================================

            result = pd.DataFrame({

                "SNP": m["SNP"],
                "CHR": m["CHR_blood"],
                "BP": m["BP_blood"],

                "A1": m["A1_blood"],
                "A2": m["A2_blood"],

                "BETA_blood": m["BETA_blood"],
                "SE_blood": m["SE_blood"],
                "P_blood": m["P_blood"],
                "EAF_blood": m["EAF_blood"],
                "N_blood": m["N_blood"],

                "BETA_FT3": m["BETA_FT3"],
                "SE_FT3": m["SE_FT3"],
                "P_FT3": m["P_FT3"],
                "EAF_FT3": m["EAF_FT3"],
                "N_FT3": m["N_FT3"],

                "EAF_difference": m["EAF_difference"],
                "Alignment": m["Alignment"]

            })

            result = result.sort_values(
                ["BP", "SNP"]
            )

            qc["Harmonized"] = len(result)

            qc["Blood_GWS"] = int(
                (result["P_blood"] < 5e-8).sum()
            )

            qc["FT3_GWS"] = int(
                (result["P_FT3"] < 5e-8).sum()
            )

            qc["Blood_P_below_0.001"] = int(
                (result["P_blood"] < 0.001).sum()
            )

            qc["FT3_P_below_0.001"] = int(
                (result["P_FT3"] < 0.001).sum()
            )

            assert (
                qc["Shared_rsID"]
                ==
                qc["Coordinate_mismatch"]
                + qc["Allele_mismatch"]
                + qc["EAF_mismatch"]
                + qc["Harmonized"]
            )

            assert not result["SNP"].duplicated().any()

            result.to_csv(
                fout,
                sep="\t",
                index=False,
                header=(chrom == 1)
            )

            total.update(qc)

            summary.append({
                "Pair": f"{trait}_FT3",
                "Chromosome": chrom,
                **dict(qc)
            })

            print(
                f"Chr {chrom:02d}: "
                f"shared={qc['Shared_rsID']:,} | "
                f"harmonized={qc['Harmonized']:,}",
                flush=True
            )

            del blood, ft3, m, result

    if total["Harmonized"] == 0:
        raise RuntimeError(
            f"No harmonized SNPs for {trait}"
        )

    temporary.replace(destination)

    print(f"\n===== {trait} - FT3 SUMMARY =====")

    for key, value in total.items():
        print(f"{key}: {value:,}")

    print(
        f"Output size: "
        f"{destination.stat().st_size / 1024**2:.2f} MB"
    )

    print(f"Saved: {destination}", flush=True)

# ==========================================
# 5. FINAL QC REPORTS
# ==========================================

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    root / "04_Harmonization/"
    "Step04B_Chromosome_QC.csv",
    index=False
)

pd.DataFrame(input_qc).to_csv(
    root / "04_Harmonization/"
    "Step04B_Input_QC.csv",
    index=False
)

final = (
    summary_df
    .drop(columns="Chromosome")
    .groupby("Pair")
    .sum()
    .reset_index()
)

final.to_csv(
    root / "04_Harmonization/"
    "Step04B_Harmonization_Summary.csv",
    index=False
)

print("\n" + "=" * 60)
print("FINAL HARMONIZATION SUMMARY")
print("=" * 60)

print(final.to_string(index=False))

print("\nSTEP 04B COMPLETED SUCCESSFULLY")

