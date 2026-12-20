#!/usr/bin/env python3
"""
Figure 1. Study workflow for the Mendelian randomization analysis of
genetically predicted free triiodothyronine (FT3) and hematological traits.

Outputs:
    Figure_1_FT3_MR_Workflow.png
    Figure_1_FT3_MR_Workflow.tiff
    Figure_1_FT3_MR_Workflow.pdf

Run on Ubuntu/WSL:
    python3 figure_1_ft3_mr_workflow_updated.py

Required package:
    pip install matplotlib
"""

from pathlib import Path

import os
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle


OUTPUT_DIR = Path(os.environ.get("FT3_RESULTS_DIR", "results/FT3")) / "Figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def add_stage(ax, x, y, w, h, number, heading, body):
    """Draw one compact workflow stage."""
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.018,rounding_size=0.025",
        linewidth=1.5,
        facecolor="white",
        edgecolor="black",
    )
    ax.add_patch(box)

    badge = Circle(
        (x + 0.045, y + h - 0.045),
        0.027,
        linewidth=1.3,
        facecolor="white",
        edgecolor="black",
    )
    ax.add_patch(badge)
    ax.text(
        x + 0.045,
        y + h - 0.045,
        str(number),
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
    )

    ax.text(
        x + w / 2,
        y + h * 0.68,
        heading,
        ha="center",
        va="center",
        fontsize=12,
        fontweight="bold",
    )
    ax.text(
        x + w / 2,
        y + h * 0.35,
        body,
        ha="center",
        va="center",
        fontsize=10.2,
        linespacing=1.25,
        wrap=True,
    )


def arrow(ax, start, end):
    """Draw a clean arrow between stages."""
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=15,
            linewidth=1.5,
            connectionstyle="arc3,rad=0.0",
            shrinkA=4,
            shrinkB=4,
        )
    )


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig, ax = plt.subplots(figsize=(13.5, 7.5))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(
        0.5,
        0.94,
        "Study workflow",
        ha="center",
        va="center",
        fontsize=20,
        fontweight="bold",
    )
    ax.text(
        0.5,
        0.895,
        "Mendelian randomization analysis of genetically predicted FT3 "
        "and 25 hematological traits",
        ha="center",
        va="center",
        fontsize=11.5,
    )

    w, h = 0.24, 0.24

    stages = [
        (0.06, 0.55, 1, "Exposure GWAS",
         "Free triiodothyronine (FT3)\n"
         "59,061 euthyroid participants"),
        (0.38, 0.55, 2, "Instrument selection",
         "Genome-wide significance\n"
         "P < 5 × 10⁻⁸\n"
         "401 variants"),
        (0.70, 0.55, 3, "LD clumping",
         "r² < 0.001\n"
         "10,000 kb window\n"
         "6 independent SNPs"),
        (0.70, 0.16, 4, "Outcome GWAS",
         "25 quantitative\n"
         "hematological traits"),
        (0.38, 0.16, 5, "Data harmonization",
         "Alignment of exposure and\n"
         "outcome effect alleles\n"
         "6 SNPs retained"),
        (0.06, 0.16, 6, "MR and robustness analyses",
         "IVW, weighted median,\n"
         "MR-Egger and mode methods\n"
         "Heterogeneity, MR-PRESSO,\n"
         "leave-one-out and Steiger"),
    ]

    for x, y, n, heading, body in stages:
        add_stage(ax, x, y, w, h, n, heading, body)

    # Top row arrows
    arrow(ax, (0.06 + w, 0.55 + h / 2), (0.38, 0.55 + h / 2))
    arrow(ax, (0.38 + w, 0.55 + h / 2), (0.70, 0.55 + h / 2))

    # Downward transition
    arrow(ax, (0.70 + w / 2, 0.55), (0.70 + w / 2, 0.16 + h))

    # Bottom row arrows run right to left
    arrow(ax, (0.70, 0.16 + h / 2), (0.38 + w, 0.16 + h / 2))
    arrow(ax, (0.38, 0.16 + h / 2), (0.06 + w, 0.16 + h / 2))

    ax.text(
        0.5,
        0.055,
        "Primary analysis: inverse variance weighted method",
        ha="center",
        va="center",
        fontsize=10.5,
        fontstyle="italic",
    )

    fig.tight_layout()

    stem = OUTPUT_DIR / "Figure_1_FT3_MR_Workflow"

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

    print("Saved:")
    print(stem.with_suffix(".png"))
    print(stem.with_suffix(".tiff"))
    print(stem.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
