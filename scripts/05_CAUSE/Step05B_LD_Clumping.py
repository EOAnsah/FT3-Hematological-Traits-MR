
import subprocess

import os
import pandas as pd

from pathlib import Path

root = Path.cwd()

input_dir = root / "05_CAUSE_Inputs"

clump_dir = input_dir / "Clumping"

out_dir = input_dir / "Clumping_Results"

ref = root.parent / (
    "MVMR/04_joint_clumping/reference/EUR"
)

plink = Path(os.environ.get("PLINK_EXECUTABLE", "plink"))

directions = {
    "Hb_to_FT3": "Hb_FT3",
    "Hct_to_FT3": "Hct_FT3",
    "RBC_to_FT3": "RBC_FT3",
    "FT3_to_Hb": "Hb_FT3",
    "FT3_to_Hct": "Hct_FT3",
    "FT3_to_RBC": "RBC_FT3"
}

# ==========================================
# 1. WINDOWS PATH CONVERSION
# ==========================================

def windows_path(path):

    return subprocess.check_output(
        ["wslpath", "-w", str(path)],
        text=True
    ).strip()

assert plink.exists()

for suffix in [".bed", ".bim", ".fam"]:
    assert Path(str(ref) + suffix).exists()

summary = []

# ==========================================
# 2. DIRECTION-SPECIFIC CLUMPING
# ==========================================

for direction, pair in directions.items():

    print("\n" + "=" * 60)
    print(f"LD CLUMPING: {direction}")
    print("=" * 60, flush=True)

    clump_file = (
        clump_dir / f"{direction}.txt"
    )

    prefix = out_dir / direction

    assert clump_file.exists()

    initial = pd.read_csv(
        clump_file,
        sep="\t"
    )

    assert not initial["SNP"].duplicated().any()

    assert initial["P"].lt(0.001).all()

    print(
        f"Candidate SNPs: {len(initial):,}",
        flush=True
    )

    # Remove stale clumping output if rerunning

    clumped_file = Path(
        str(prefix) + ".clumped"
    )

    if clumped_file.exists():
        clumped_file.unlink()

    command = [
        str(plink),

        "--bfile",
        windows_path(ref),

        "--clump",
        windows_path(clump_file),

        "--clump-snp-field", "SNP",

        "--clump-field", "P",

        "--clump-p1", "0.001",

        "--clump-p2", "0.001",

        "--clump-r2", "0.01",

        "--clump-kb", "10000",

        "--threads", "4",

        "--memory", "4000",

        "--out",
        windows_path(prefix)
    ]

    subprocess.run(
        command,
        check=True
    )

    assert clumped_file.exists(), (
        f"No clumped file: {direction}"
    )

    # ======================================
    # 3. EXTRACT INDEPENDENT SNPs
    # ======================================

    clumped = pd.read_csv(
        clumped_file,
        sep=r"\s+"
    )

    retained = clumped["SNP"].astype(str)

    assert len(retained) > 0
    assert not retained.duplicated().any()

    assert set(retained).issubset(
        set(initial["SNP"])
    )

    snp_file = (
        out_dir /
        f"{direction}_Independent_SNPs.txt"
    )

    retained.to_csv(
        snp_file,
        index=False,
        header=False
    )

    # ======================================
    # 4. EXTRACT CAUSE ASSOCIATION DATA
    # ======================================

    candidate_file = (
        input_dir / pair /
        f"{direction}_Candidates.tsv.gz"
    )

    candidates = pd.read_csv(
        candidate_file,
        sep="\t"
    )

    selected = candidates.loc[
        candidates["SNP"].isin(retained)
    ].copy()

    assert len(selected) == len(retained)

    reverse = direction.endswith("_to_FT3")

    exposure = "blood" if reverse else "FT3"

    outcome = "FT3" if reverse else "blood"

    cause_data = pd.DataFrame({

        "snp": selected["SNP"],

        "beta_hat_1":
            selected[f"BETA_{exposure}"],

        "se_hat_1":
            selected[f"SE_{exposure}"],

        "beta_hat_2":
            selected[f"BETA_{outcome}"],

        "se_hat_2":
            selected[f"SE_{outcome}"],

        "p1": selected[f"P_{exposure}"],

        "p2": selected[f"P_{outcome}"]

    })

    cause_data = cause_data.sort_values(
        ["p1", "snp"]
    )

    assert not cause_data.isna().any().any()

    assert cause_data["se_hat_1"].gt(0).all()

    assert cause_data["se_hat_2"].gt(0).all()

    assert cause_data["p1"].lt(0.001).all()

    cause_file = (
        out_dir /
        f"{direction}_CAUSE_Data.tsv.gz"
    )

    cause_data.to_csv(
        cause_file,
        sep="\t",
        index=False,
        compression="gzip"
    )

    n = len(cause_data)

    gws = int(
        cause_data["p1"].lt(5e-8).sum()
    )

    summary.append({

        "Direction": direction,

        "Candidate_SNPs": len(initial),

        "Independent_SNPs": n,

        "Removed_by_clumping":
            len(initial) - n,

        "Retained_percent":
            100 * n / len(initial),

        "Independent_GWS_SNPs": gws,

        "Independent_SubGWS_SNPs":
            n - gws

    })

    print(f"\n===== {direction} SUMMARY =====")

    print(f"Candidate SNPs: {len(initial):,}")

    print(f"Independent SNPs: {n:,}")

    print(f"Genome-wide significant: {gws:,}")

    print(f"Sub-genome-wide significant: {n-gws:,}")

    print(
        f"Retained: "
        f"{100*n/len(initial):.3f}%"
    )

    print(f"Saved: {cause_file}", flush=True)

# ==========================================
# 5. FINAL SUMMARY
# ==========================================

summary = pd.DataFrame(summary)

summary.to_csv(
    input_dir / "Step05B_Clumping_Summary.csv",
    index=False
)

assert len(summary) == 6

print("\n" + "=" * 60)
print("FINAL LD CLUMPING SUMMARY")
print("=" * 60)

print(summary.to_string(index=False))

print("\nSTEP 05B COMPLETED SUCCESSFULLY")

