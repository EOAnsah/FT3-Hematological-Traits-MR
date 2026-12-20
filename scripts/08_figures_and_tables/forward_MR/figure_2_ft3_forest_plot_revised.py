#!/usr/bin/env python3
"""
Publication-ready Figure 2 forest plot for genetically predicted FT3
and 25 hematological traits.

Input:
    FT3_IVW_FDR_Bonferroni.csv

Required columns:
    outcome, b, se, pval, FDR, Bonferroni

Outputs:
    Figure_2_FT3_Hematological_Traits_Forest_Revised.png
    Figure_2_FT3_Hematological_Traits_Forest_Revised.tiff
    Figure_2_FT3_Hematological_Traits_Forest_Revised.pdf
"""

from pathlib import Path

import os
import sys
import textwrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE_DIR = Path(os.environ.get("FT3_RESULTS_DIR", "results/FT3"))
TABLE_DIR = BASE_DIR / "Tables"
OUTPUT_DIR = BASE_DIR / "Figures"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

CANDIDATE_FILES = [
    TABLE_DIR / "FT3_IVW_FDR_Bonferroni.csv",
    BASE_DIR / "FT3_IVW_FDR_Bonferroni.csv",
    OUTPUT_DIR / "FT3_IVW_FDR_Bonferroni.csv",
]

GROUP_ORDER = ["Erythroid lineage", "Platelet lineage", "Leukocyte lineage"]

TRAIT_GROUPS = {
    "Red blood cell count": "Erythroid lineage",
    "Hematocrit": "Erythroid lineage",
    "Hemoglobin concentration": "Erythroid lineage",
    "Mean corpuscular volume": "Erythroid lineage",
    "Mean corpuscular hemoglobin concentration": "Erythroid lineage",
    "Red cell distribution width": "Erythroid lineage",
    "Reticulocyte count": "Erythroid lineage",
    "Reticulocyte fraction of red cells": "Erythroid lineage",
    "Immature fraction of reticulocytes": "Erythroid lineage",
    "High light scatter reticulocyte count": "Erythroid lineage",
    "High light scatter reticulocyte percentage of red cells": "Erythroid lineage",
    "Platelet count": "Platelet lineage",
    "Plateletcrit": "Platelet lineage",
    "Mean platelet volume": "Platelet lineage",
    "Platelet distribution width": "Platelet lineage",
    "White blood cell count": "Leukocyte lineage",
    "Eosinophil counts": "Leukocyte lineage",
    "Eosinophil percentage of white cells": "Leukocyte lineage",
    "Basophil percentage of white cells": "Leukocyte lineage",
    "Monocyte count": "Leukocyte lineage",
    "Monocyte percentage of white cells": "Leukocyte lineage",
    "Lymphocyte counts": "Leukocyte lineage",
    "Neutrophil percentage of white cells": "Leukocyte lineage",
    "Sum eosinophil basophil counts": "Leukocyte lineage",
    "Sum basophil neutrophil counts": "Leukocyte lineage",
}

DISPLAY_LABELS = {
    "Red blood cell count": "RBC count",
    "Hemoglobin concentration": "Hemoglobin",
    "Mean corpuscular volume": "MCV",
    "Mean corpuscular hemoglobin concentration": "MCHC",
    "Reticulocyte fraction of red cells": "Reticulocyte fraction",
    "Immature fraction of reticulocytes": "Immature reticulocyte fraction",
    "High light scatter reticulocyte count": "High-light scatter reticulocyte count",
    "High light scatter reticulocyte percentage of red cells": "High-light scatter reticulocyte %",
    "Eosinophil counts": "Eosinophil count",
    "Eosinophil percentage of white cells": "Eosinophil %",
    "Basophil percentage of white cells": "Basophil %",
    "Monocyte percentage of white cells": "Monocyte %",
    "Lymphocyte counts": "Lymphocyte count",
    "Neutrophil percentage of white cells": "Neutrophil %",
    "Sum eosinophil basophil counts": "Eosinophil + basophil count",
    "Sum basophil neutrophil counts": "Basophil + neutrophil count",
}

def locate_file():
    for path in CANDIDATE_FILES:
        if path.exists():
            return path
    matches = sorted(BASE_DIR.rglob("FT3_IVW_FDR_Bonferroni*.csv"))
    if matches:
        return matches[0]
    raise FileNotFoundError(f"Place FT3_IVW_FDR_Bonferroni.csv in {TABLE_DIR}")

def clean_trait(value):
    return str(value).split(" ||")[0].strip()

def format_p(p):
    if pd.isna(p):
        return "NA"
    return f"{p:.2e}" if p < 1e-4 else f"{p:.4f}"

def classify(row):
    if row["Bonferroni"] < 0.05:
        return "Bonferroni"
    if row["FDR"] < 0.05:
        return "FDR"
    if row["pval"] < 0.05:
        return "Nominal"
    return "Not significant"

def symbol(category):
    return {
        "Bonferroni": "***",
        "FDR": "**",
        "Nominal": "*",
        "Not significant": "",
    }[category]

def marker_sizes(se, low=35, high=125):
    weights = 1 / np.square(se.to_numpy(dtype=float))
    if np.allclose(weights.max(), weights.min()):
        return np.full(len(weights), (low + high) / 2)
    return low + (weights - weights.min()) / (weights.max() - weights.min()) * (high - low)

def prepare_data(path):
    df = pd.read_csv(path)
    required = {"outcome", "b", "se", "pval", "FDR", "Bonferroni"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")

    df = df.copy()
    df["trait"] = df["outcome"].map(clean_trait)
    df["display_trait"] = df["trait"].map(DISPLAY_LABELS).fillna(df["trait"])
    df["group"] = df["trait"].map(TRAIT_GROUPS).fillna("Other traits")
    df["lower"] = df["b"] - 1.96 * df["se"]
    df["upper"] = df["b"] + 1.96 * df["se"]
    df["significance"] = df.apply(classify, axis=1)
    df["symbol"] = df["significance"].map(symbol)
    df["marker_size"] = marker_sizes(df["se"])
    rank = {g: i for i, g in enumerate(GROUP_ORDER)}
    df["group_rank"] = df["group"].map(rank).fillna(len(GROUP_ORDER))
    return df.sort_values(["group_rank", "pval", "display_trait"]).reset_index(drop=True)

def draw_points(ax, df, y):
    styles = {
        "Bonferroni": ("s", True),
        "FDR": ("D", True),
        "Nominal": ("s", False),
        "Not significant": ("o", False),
    }
    for i, row in df.iterrows():
        yi = y[i]
        marker, filled = styles[row["significance"]]
        ax.plot([row["lower"], row["upper"]], [yi, yi], lw=1.15, zorder=2)
        ax.plot([row["lower"], row["lower"]], [yi - 0.10, yi + 0.10], lw=1.0, zorder=2)
        ax.plot([row["upper"], row["upper"]], [yi - 0.10, yi + 0.10], lw=1.0, zorder=2)
        kwargs = dict(marker=marker, s=row["marker_size"], linewidths=1.1, zorder=3)
        if not filled:
            kwargs["facecolors"] = "none"
        ax.scatter(row["b"], yi, **kwargs)

def main():
    data_file = locate_file()
    df = prepare_data(data_file)
    n = len(df)
    y = np.arange(n, 0, -1)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(13.2, max(10.5, 0.39 * n + 2.1)))
    gs = GridSpec(1, 4, width_ratios=[1.55, 4.35, 5.20, 1.55], wspace=0.018, figure=fig)

    ax_group = fig.add_subplot(gs[0, 0])
    ax_trait = fig.add_subplot(gs[0, 1], sharey=ax_group)
    ax_forest = fig.add_subplot(gs[0, 2], sharey=ax_group)
    ax_p = fig.add_subplot(gs[0, 3], sharey=ax_group)

    ymin, ymax = 0.25, n + 1.35
    for ax in (ax_group, ax_trait, ax_p):
        ax.set_xlim(0, 1)
        ax.set_ylim(ymin, ymax)
        ax.axis("off")

    ax_forest.set_ylim(ymin, ymax)
    ax_forest.axvline(0, linestyle="--", linewidth=0.9, alpha=0.65, zorder=1)
    draw_points(ax_forest, df, y)

    ci = np.concatenate([df["lower"].to_numpy(), df["upper"].to_numpy()])
    lim = max(abs(np.nanmin(ci)), abs(np.nanmax(ci)))
    lim = np.ceil((lim * 1.18) / 0.05) * 0.05
    ax_forest.set_xlim(-lim, lim)
    ax_forest.set_yticks([])
    for spine in ("top", "right", "left"):
        ax_forest.spines[spine].set_visible(False)
    ax_forest.tick_params(axis="x", labelsize=9)
    ax_forest.set_xlabel("IVW β (95% CI)", fontsize=10.5, labelpad=7)

    for i, row in df.iterrows():
        yi = y[i]
        strong = row["FDR"] < 0.05
        ax_trait.text(
            0.02, yi, row["display_trait"],
            ha="left", va="center", fontsize=9.2,
            fontweight="bold" if strong else "normal"
        )
        ptxt = format_p(row["pval"])
        if row["symbol"]:
            ptxt += f" {row['symbol']}"
        ax_p.text(
            0.98, yi, ptxt,
            ha="right", va="center", fontsize=9.2,
            fontweight="bold" if strong else "normal"
        )

    ranges = []
    for group in df["group"].drop_duplicates():
        idx = df.index[df["group"] == group].to_numpy()
        gy = y[idx]
        ranges.append((group, gy.min(), gy.max()))
        ax_group.text(
            0.5, (gy.min() + gy.max()) / 2,
            "\n".join(textwrap.wrap(group, width=18)),
            ha="center", va="center", fontsize=9.7,
            fontweight="bold", linespacing=1.15
        )

    all_axes = [ax_group, ax_trait, ax_forest, ax_p]
    for i in range(len(ranges) - 1):
        boundary = ranges[i][1] - 0.5
        for ax in all_axes:
            ax.axhline(boundary, linewidth=0.75, alpha=0.75)

    header_y = n + 0.88
    ax_group.text(0.5, header_y, "Trait group", ha="center", va="bottom",
                  fontsize=10.6, fontweight="bold")
    ax_trait.text(0.02, header_y, "Hematological trait", ha="left", va="bottom",
                  fontsize=10.6, fontweight="bold")
    ax_forest.text(0.5, 1.012, "IVW β (95% CI)", transform=ax_forest.transAxes,
                   ha="center", va="bottom", fontsize=10.6, fontweight="bold")
    ax_p.text(0.98, header_y, "P value", ha="right", va="bottom",
              fontsize=10.6, fontweight="bold")

    for ax in all_axes:
        ax.axhline(n + 0.66, linewidth=1.0)

    fig.suptitle(
        "Associations of genetically predicted FT3 with hematological traits",
        fontsize=14.5, fontweight="bold", y=0.993
    )
    fig.text(
        0.5, 0.012,
        "*** Bonferroni-adjusted P < 0.05; ** FDR-adjusted P < 0.05; "
        "* nominal P < 0.05. Marker size is proportional to inverse-variance weight.",
        ha="center", va="bottom", fontsize=8.7
    )

    fig.subplots_adjust(left=0.035, right=0.985, top=0.952, bottom=0.072)

    stem = OUTPUT_DIR / "Figure_2_FT3_Hematological_Traits_Forest_Revised"
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, bbox_inches="tight",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)

    print(f"Input file: {data_file}")
    print("Saved:")
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".tiff"))
    print(stem.with_suffix(".pdf"))

if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
