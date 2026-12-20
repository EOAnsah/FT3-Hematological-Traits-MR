#!/usr/bin/env python3
"""
Figure 3. Comparison of Mendelian randomization estimates across methods
for genetically predicted free triiodothyronine (FT3) and the seven
FDR-significant hematological traits.

Methods displayed:
    - MR-Egger
    - Weighted median
    - Inverse variance weighted
    - Simple mode
    - MR-PRESSO

Inputs:
    Table_S3_FT3_Complementary_MR_Methods.csv
    FT3_MR_PRESSO_Publication_Table_corrected(2).csv

Outputs:
    Figure_3_FT3_MR_Method_Comparison.png
    Figure_3_FT3_MR_Method_Comparison.tiff
    Figure_3_FT3_MR_Method_Comparison.pdf

Run on Ubuntu/WSL:
    python3 figure_3_ft3_mr_method_comparison.py

Required packages:
    pip install pandas numpy matplotlib
"""

from pathlib import Path

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


# ---------------------------------------------------------------------
# PATHS
# ---------------------------------------------------------------------

BASE_DIR = Path(os.environ.get("FT3_RESULTS_DIR", "results/FT3"))

TABLE_DIR = BASE_DIR / "Tables"
OUTPUT_DIR = BASE_DIR / "Figures"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

MR_CANDIDATES = [
    TABLE_DIR / "Table_S3_FT3_Complementary_MR_Methods.csv",
    BASE_DIR / "Table_S3_FT3_Complementary_MR_Methods.csv",
]

PRESSO_CANDIDATES = [
    TABLE_DIR / "FT3_MR_PRESSO_Publication_Table_corrected(2).csv",
    TABLE_DIR / "FT3_MR_PRESSO_Publication_Table_corrected.csv",
    TABLE_DIR / "FT3_MR_PRESSO_results_clean(2).csv",
    BASE_DIR / "FT3_MR_PRESSO_Publication_Table_corrected(2).csv",
]


# ---------------------------------------------------------------------
# DISPLAY SETTINGS
# ---------------------------------------------------------------------

METHOD_ORDER = [
    "MR Egger",
    "Weighted median",
    "Inverse variance weighted",
    "Simple mode",
    "MR-PRESSO",
]

METHOD_LABELS = {
    "MR Egger": "MR-Egger",
    "Weighted median": "Weighted median",
    "Inverse variance weighted": "IVW",
    "Simple mode": "Simple mode",
    "MR-PRESSO": "MR-PRESSO",
}

OUTCOME_ORDER = [
    "Red blood cell count",
    "Mean corpuscular volume",
    "Hemoglobin concentration",
    "Hematocrit",
    "Platelet count",
    "Mean platelet volume",
    "Basophil percentage of white cells",
]

OUTCOME_LABELS = {
    "Red blood cell count": "RBC count",
    "Mean corpuscular volume": "MCV",
    "Hemoglobin concentration": "Hemoglobin",
    "Hematocrit": "Hematocrit",
    "Platelet count": "Platelet count",
    "Mean platelet volume": "Mean platelet volume",
    "Basophil percentage of white cells": "Basophil %",
}

METHOD_MARKERS = {
    "MR Egger": "o",
    "Weighted median": "s",
    "Inverse variance weighted": "D",
    "Simple mode": "^",
    "MR-PRESSO": "P",
}


# ---------------------------------------------------------------------
# HELPERS
# ---------------------------------------------------------------------

def find_file(candidates, pattern):
    for path in candidates:
        if path.exists():
            return path

    matches = sorted(BASE_DIR.rglob(pattern))
    if matches:
        return matches[0]

    raise FileNotFoundError(
        f"Could not find a file matching {pattern}. "
        f"Place the required CSV in {TABLE_DIR}"
    )


def clean_outcome(value):
    return str(value).split(" ||")[0].strip()


def format_pvalue(p):
    if pd.isna(p):
        return "NA"
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def prepare_standard_mr(path):
    df = pd.read_csv(path)

    required = {"outcome", "method", "b", "se", "pval"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Complementary MR file is missing columns: {sorted(missing)}"
        )

    df = df.copy()
    df["outcome_clean"] = df["outcome"].map(clean_outcome)
    df = df[
        df["outcome_clean"].isin(OUTCOME_ORDER)
        & df["method"].isin(METHOD_ORDER[:-1])
    ].copy()

    df["lower"] = df["b"] - 1.96 * df["se"]
    df["upper"] = df["b"] + 1.96 * df["se"]

    return df[
        ["outcome_clean", "method", "b", "se", "lower", "upper", "pval"]
    ]


def prepare_presso(path):
    df = pd.read_csv(path)

    if "Outcome_Name" in df.columns:
        outcome_col = "Outcome_Name"
    elif "Outcome" in df.columns:
        outcome_col = "Outcome"
    else:
        raise ValueError("MR-PRESSO file has no Outcome_Name or Outcome column.")

    df = df.copy()
    df["outcome_clean"] = df[outcome_col].map(clean_outcome)
    df = df[df["outcome_clean"].isin(OUTCOME_ORDER)].copy()

    rows = []

    for _, row in df.iterrows():
        correction_available = bool(row.get("Outlier_Correction_Available", False))
        corrected_beta = row.get("Corrected_Beta", np.nan)
        corrected_se = row.get("Corrected_SE", np.nan)
        corrected_p = row.get("Corrected_P", np.nan)

        use_corrected = (
            correction_available
            and pd.notna(corrected_beta)
            and pd.notna(corrected_se)
            and float(corrected_se) > 0
        )

        if use_corrected:
            beta = float(corrected_beta)
            se = float(corrected_se)
            pval = float(corrected_p)
        else:
            beta = float(row["Raw_Beta"])
            se = float(row["Raw_SE"])
            pval = float(row["Raw_P"])

        rows.append({
            "outcome_clean": row["outcome_clean"],
            "method": "MR-PRESSO",
            "b": beta,
            "se": se,
            "lower": beta - 1.96 * se,
            "upper": beta + 1.96 * se,
            "pval": pval,
        })

    return pd.DataFrame(rows)


def assemble_data(mr_path, presso_path):
    standard = prepare_standard_mr(mr_path)
    presso = prepare_presso(presso_path)

    df = pd.concat([standard, presso], ignore_index=True)

    outcome_rank = {name: index for index, name in enumerate(OUTCOME_ORDER)}
    method_rank = {name: index for index, name in enumerate(METHOD_ORDER)}

    df["outcome_rank"] = df["outcome_clean"].map(outcome_rank)
    df["method_rank"] = df["method"].map(method_rank)

    df = df.sort_values(
        ["outcome_rank", "method_rank"]
    ).reset_index(drop=True)

    expected = len(OUTCOME_ORDER) * len(METHOD_ORDER)
    if len(df) != expected:
        print(
            f"WARNING: Expected {expected} rows but found {len(df)}. "
            "The figure will use all available estimates.",
            file=sys.stderr,
        )

    return df


# ---------------------------------------------------------------------
# PLOT
# ---------------------------------------------------------------------

def main():
    mr_path = find_file(
        MR_CANDIDATES,
        "Table_S3_FT3_Complementary_MR_Methods*.csv",
    )
    presso_path = find_file(
        PRESSO_CANDIDATES,
        "FT3_MR_PRESSO_Publication_Table_corrected*.csv",
    )

    df = assemble_data(mr_path, presso_path)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    # Build row positions with a small gap between outcomes.
    row_positions = {}
    outcome_centres = {}
    separators = []

    current_y = 0.0
    gap = 0.8

    for outcome in OUTCOME_ORDER:
        outcome_rows = df[df["outcome_clean"] == outcome]

        method_positions = []
        for method in METHOD_ORDER:
            if not outcome_rows[outcome_rows["method"] == method].empty:
                row_positions[(outcome, method)] = current_y
                method_positions.append(current_y)
                current_y += 1.0

        if method_positions:
            outcome_centres[outcome] = np.mean(method_positions)
            separators.append(current_y - 0.5)
            current_y += gap

    total_height = current_y

    fig = plt.figure(figsize=(13.5, 12.2))
    grid = GridSpec(
        1,
        4,
        width_ratios=[2.15, 2.15, 5.45, 1.70],
        wspace=0.025,
        figure=fig,
    )

    ax_outcome = fig.add_subplot(grid[0, 0])
    ax_method = fig.add_subplot(grid[0, 1], sharey=ax_outcome)
    ax_forest = fig.add_subplot(grid[0, 2], sharey=ax_outcome)
    ax_p = fig.add_subplot(grid[0, 3], sharey=ax_outcome)

    for ax in (ax_outcome, ax_method, ax_p):
        ax.set_xlim(0, 1)
        ax.set_ylim(total_height - 0.3, -1.3)
        ax.axis("off")

    ax_forest.set_ylim(total_height - 0.3, -1.3)
    ax_forest.axvline(
        0,
        linestyle="--",
        linewidth=0.9,
        alpha=0.65,
        zorder=1,
    )

    # Symmetric x limits based on all confidence intervals.
    limits = np.concatenate(
        [df["lower"].to_numpy(), df["upper"].to_numpy()]
    )
    x_limit = max(abs(np.nanmin(limits)), abs(np.nanmax(limits)))
    x_limit = np.ceil((x_limit * 1.15) / 0.05) * 0.05
    ax_forest.set_xlim(-x_limit, x_limit)

    # Draw estimates.
    for _, row in df.iterrows():
        key = (row["outcome_clean"], row["method"])
        if key not in row_positions:
            continue

        y = row_positions[key]
        marker = METHOD_MARKERS[row["method"]]

        ax_forest.plot(
            [row["lower"], row["upper"]],
            [y, y],
            linewidth=1.15,
            zorder=2,
        )
        ax_forest.plot(
            [row["lower"], row["lower"]],
            [y - 0.10, y + 0.10],
            linewidth=1.0,
            zorder=2,
        )
        ax_forest.plot(
            [row["upper"], row["upper"]],
            [y - 0.10, y + 0.10],
            linewidth=1.0,
            zorder=2,
        )

        significant = row["pval"] < 0.05

        fill = "black" if significant else "white"

        ax_forest.scatter(
            row["b"],
            y,
            marker=marker,
            s=58 if row["method"] != "MR-PRESSO" else 70,
            c=fill,
            edgecolors="black",
            linewidths=1.2,
            zorder=3,
        )

        ax_method.text(
            0.02,
            y,
            METHOD_LABELS[row["method"]],
            ha="left",
            va="center",
            fontsize=9.3,
            fontweight=(
                "bold"
                if row["method"] in ["Inverse variance weighted", "MR-PRESSO"]
                else "normal"
            ),
        )

        p_text = format_pvalue(row["pval"])
        if row["pval"] < 0.05:
            p_text += " *"

        ax_p.text(
            0.98,
            y,
            p_text,
            ha="right",
            va="center",
            fontsize=9.3,
            fontweight="bold" if row["pval"] < 0.05 else "normal",
        )

    # Outcome labels.
    for outcome, centre in outcome_centres.items():
        ax_outcome.text(
            0.52,
            centre,
            OUTCOME_LABELS.get(outcome, outcome),
            ha="center",
            va="center",
            fontsize=10,
            fontweight="bold",
            wrap=True,
        )

    # Group separators.
    all_axes = [ax_outcome, ax_method, ax_forest, ax_p]
    for boundary in separators[:-1]:
        for ax in all_axes:
            ax.axhline(
                boundary + gap / 2,
                linewidth=0.75,
                alpha=0.75,
            )

    # Column headers.
    header_y = -0.75

    ax_outcome.text(
        0.5,
        header_y,
        "Hematological trait",
        ha="center",
        va="bottom",
        fontsize=10.8,
        fontweight="bold",
    )
    ax_method.text(
        0.02,
        header_y,
        "MR method",
        ha="left",
        va="bottom",
        fontsize=10.8,
        fontweight="bold",
    )
    ax_forest.text(
        0.5,
        1.012,
        "β (95% CI)",
        transform=ax_forest.transAxes,
        ha="center",
        va="bottom",
        fontsize=10.8,
        fontweight="bold",
    )
    ax_p.text(
        0.98,
        header_y,
        "P value",
        ha="right",
        va="bottom",
        fontsize=10.8,
        fontweight="bold",
    )

    for ax in all_axes:
        ax.axhline(-0.38, linewidth=1.0)

    ax_forest.set_yticks([])
    for spine in ("top", "right", "left"):
        ax_forest.spines[spine].set_visible(False)
    ax_forest.tick_params(axis="x", labelsize=9.2)
    ax_forest.set_xlabel(
        "Causal estimate for genetically predicted FT3",
        fontsize=10.5,
        labelpad=7,
    )

    fig.suptitle(
        "Comparison of MR estimates for FT3 and hematological traits",
        fontsize=14.8,
        fontweight="bold",
        y=0.992,
    )

    fig.text(
        0.5,
        0.014,
        "* P < 0.05. Filled markers indicate nominal statistical significance. "
        "MR-PRESSO estimates are outlier-corrected when correction was available; "
        "otherwise, raw MR-PRESSO estimates are shown.",
        ha="center",
        va="bottom",
        fontsize=8.8,
    )

    fig.subplots_adjust(
        left=0.035,
        right=0.985,
        top=0.952,
        bottom=0.07,
    )

    stem = OUTPUT_DIR / "Figure_3_FT3_MR_Method_Comparison"

    fig.savefig(
        stem.with_suffix(".png"),
        dpi=600,
        bbox_inches="tight",
    )
    fig.savefig(
        stem.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    fig.savefig(
        stem.with_suffix(".pdf"),
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Complementary MR file: {mr_path}")
    print(f"MR-PRESSO file: {presso_path}")
    print("Saved:")
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".tiff"))
    print(stem.with_suffix(".pdf"))


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
