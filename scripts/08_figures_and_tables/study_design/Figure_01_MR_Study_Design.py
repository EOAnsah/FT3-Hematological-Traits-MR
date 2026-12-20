from pathlib import Path

import os
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib import font_manager

# ============================================================
# 01. OUTPUT DIRECTORY AND TYPOGRAPHY
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Outputs"
OUT.mkdir(parents=True, exist_ok=True)

# Locate Arial from Windows fonts
font_dir = Path(os.environ.get(
    "FT3_FONT_DIR", "fonts"
))
arial = font_dir / "arial.ttf"
arial_bold = font_dir / "arialbd.ttf"

for font in [arial, arial_bold]:
    if font.exists():
        font_manager.fontManager.addfont(str(font))

available = {
    f.name for f in font_manager.fontManager.ttflist
}

FONT = "Arial" if "Arial" in available else "DejaVu Sans"

plt.rcParams.update({
    "font.family": FONT,
    "font.size": 12,
    "axes.titlesize": 12,
    "axes.labelsize": 12,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})

# ============================================================
# 02. COLOUR PALETTE
# ============================================================

BLUE = "#245B91"
BLUE_BG = "#E8F0F8"

GREEN = "#287C68"
GREEN_BG = "#E5F2ED"

RED = "#A34F49"
RED_BG = "#F7EAE8"

PURPLE = "#76549D"
PURPLE_BG = "#F0EAF7"

GOLD = "#A77927"
GOLD_BG = "#FFF4DC"

GREY = "#536273"
GREY_BG = "#F0F3F6"

BLACK = "#20252B"
BLOCKED = "#C14444"

# ============================================================
# 03. FIGURE CANVAS
# ============================================================

fig = plt.figure(figsize=(12, 14.5))

ax = fig.add_axes([0.025, 0.025, 0.95, 0.95])

ax.set_xlim(0, 120)
ax.set_ylim(145, 0)
ax.axis("off")

# ============================================================
# 04. DRAWING FUNCTIONS
# ============================================================

def text(x, y, label, bold=False, color=BLACK,
         ha="center", va="center"):

    return ax.text(
        x, y, label,
        fontsize=12,
        fontweight="bold" if bold else "normal",
        color=color,
        ha=ha,
        va=va,
        linespacing=1.4,
        zorder=5
    )


def box(x, y, w, h, label=None,
        face=GREY_BG, edge=GREY,
        bold=False, radius=0.7):

    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.15,rounding_size={radius}",
        linewidth=1.1,
        edgecolor=edge,
        facecolor=face,
        zorder=3
    )

    ax.add_patch(patch)

    if label:
        text(
            x + w / 2,
            y + h / 2,
            label,
            bold=bold,
            color=edge
        )

    return patch


def arrow(x1, y1, x2, y2,
          color=GREY, lw=1.4,
          dashed=False, rad=0):

    patch = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        mutation_scale=12,
        linewidth=lw,
        linestyle="--" if dashed else "-",
        color=color,
        connectionstyle=f"arc3,rad={rad}",
        shrinkA=0,
        shrinkB=0,
        zorder=2
    )

    ax.add_patch(patch)


def line(xs, ys, color=GREY,
         dashed=False, lw=1.4):

    ax.plot(
        xs, ys,
        color=color,
        linewidth=lw,
        linestyle="--" if dashed else "-",
        solid_capstyle="round",
        zorder=1
    )


def cross(x, y, size=0.65):

    ax.plot(
        [x-size, x+size],
        [y-size, y+size],
        color=BLOCKED,
        linewidth=2,
        zorder=6
    )

    ax.plot(
        [x-size, x+size],
        [y+size, y-size],
        color=BLOCKED,
        linewidth=2,
        zorder=6
    )


def panel_title(x, y, letter, title, center):

    text(x, y, letter, bold=True, ha="left")
    text(center, y, title, bold=True)


def section_box(x, y, w, h, title, lines,
                face, edge):

    box(x, y, w, h, face=face, edge=edge)

    text(
        x+w/2, y+2.5,
        title, bold=True, color=edge
    )

    if lines:
        top = y+5.8
        bottom = y+h-2.1

        if len(lines) == 1:
            positions = [(top+bottom)/2]
        else:
            positions = [
                top + i*(bottom-top)/(len(lines)-1)
                for i in range(len(lines))
            ]

        for yy, label in zip(positions, lines):
            text(x+w/2, yy, label, color=edge)


# ============================================================
# PANEL A. UNIVARIABLE MR ASSUMPTIONS
# ============================================================

panel_title(
    1, 2, "A",
    "Univariable Mendelian randomization",
    29.5
)

# Nodes
box(
    1, 15, 15, 8,
    "Genetic\ninstruments",
    BLUE_BG, BLUE, True
)

box(
    22, 15, 15, 8,
    "Exposure\n(FT3)",
    GREEN_BG, GREEN, True
)

box(
    43, 15, 15, 8,
    "Hematological\ntrait",
    RED_BG, RED, True
)

box(
    31, 6, 19, 5.5,
    "Confounders",
    GREY_BG, GREY, True
)

# Permitted causal paths
arrow(16, 19, 22, 19, BLUE)
arrow(37, 19, 43, 19, BLUE)

# Confounding paths
arrow(34, 11.5, 29.5, 15)
arrow(47, 11.5, 50.5, 15)

# Assumption 2: independence
line(
    [8.5, 8.5, 31],
    [15, 8.75, 8.75],
    BLOCKED, True
)

cross(19.5, 8.75)

# Assumption 3: exclusion restriction
line(
    [8.5, 8.5, 50.5, 50.5],
    [23, 27, 27, 23],
    BLOCKED, True
)

cross(29.5, 27)

# Assumption labels
text(19, 16.5, "1", True, BLUE)
text(19.5, 6.5, "2", True, BLOCKED)
text(29.5, 29.2, "3", True, BLOCKED)

# ============================================================
# PANEL B. MULTIVARIABLE MR ASSUMPTIONS
# ============================================================

panel_title(
    62, 2, "B",
    "Multivariable Mendelian randomization",
    90
)

box(
    62, 16, 15, 8,
    "Joint genetic\ninstruments",
    BLUE_BG, BLUE, True
)

box(
    105, 16, 14, 8,
    "Hematological\ntrait",
    RED_BG, RED, True
)

hormones = [
    ("FT3", 9),
    ("FT4", 17.5),
    ("TSH", 26)
]

for hormone, yy in hormones:

    box(
        84, yy, 13, 5,
        hormone,
        GREEN_BG, GREEN, True
    )

    arrow(77, 20, 84, yy+2.5, BLUE)
    arrow(97, yy+2.5, 105, 20, GREEN)

# Confounders and prohibited associations
box(
    99, 5, 19, 4.5,
    "Confounders",
    GREY_BG, GREY
)

for hormone, yy in hormones:
    arrow(
        99, 7.25,
        97, yy+2.5,
        GREY, lw=0.9,
        rad=-0.13
    )

arrow(110, 9.5, 112, 16)

line(
    [69.5, 69.5, 99],
    [16, 7.25, 7.25],
    BLOCKED, True
)

cross(82, 7.25)

line(
    [69.5, 69.5, 112, 112],
    [24, 34, 34, 24],
    BLOCKED, True
)

cross(90, 34)

# ============================================================
# SHARED ASSUMPTION LEGEND
# ============================================================

text(
    1, 38,
    "1  Relevance",
    True, BLUE, ha="left"
)

text(
    1, 41,
    "Genetic association with exposure",
    ha="left"
)

text(
    42, 38,
    "2  Independence",
    True, BLOCKED, ha="left"
)

text(
    42, 41,
    "Independent of confounders",
    ha="left"
)

text(
    81, 38,
    "3  Exclusion restriction",
    True, BLOCKED, ha="left"
)

text(
    81, 41,
    "No pathway outside exposure(s)",
    ha="left"
)

line([1, 119], [44, 44], "#B9C2CB", lw=0.8)

# ============================================================
# PANEL C. STUDY WORKFLOW
# ============================================================

panel_title(
    1, 47, "C",
    "Study design and analytical workflow",
    60
)

# ------------------------------------------------------------
# GWAS DATA SOURCES
# ------------------------------------------------------------

section_box(
    5, 51, 53, 13,
    "Thyroid hormone GWAS",
    [
        "ThyroidOmics Consortium",
        "Sterenborg et al. (2024)",
        "FT3, FT4 and TSH"
    ],
    GREEN_BG, GREEN
)

section_box(
    62, 51, 53, 13,
    "Hematological trait GWAS",
    [
        "Astle (2016); Vuckovic (2020)",
        "25 hematological traits",
        "11 erythroid, 4 platelet, 10 leukocyte"
    ],
    RED_BG, RED
)

# Merge source branches
line(
    [31.5, 31.5, 88.5, 88.5],
    [64, 66, 66, 64]
)

arrow(60, 66, 60, 68)

# ------------------------------------------------------------
# INSTRUMENT SELECTION
# ------------------------------------------------------------

section_box(
    22, 68, 76, 11,
    "FT3 instrument selection and harmonization",
    [
        "P < 5 × 10⁻⁸; LD r² < 0.001; 10 Mb",
        "6 independent SNPs; F > 10"
    ],
    GREY_BG, GREY
)

arrow(60, 79, 60, 82)

# ------------------------------------------------------------
# FORWARD MR
# ------------------------------------------------------------

section_box(
    22, 82, 76, 15,
    "Forward univariable MR",
    [
        "FT3 → 25 hematological traits",
        "IVW, weighted median, MR-Egger and modes",
        "MR-PRESSO, Cochran's Q, Steiger and leave-one-out"
    ],
    BLUE_BG, BLUE
)

arrow(60, 97, 60, 100)

# ------------------------------------------------------------
# SELECTION FOR FOLLOW-UP
# ------------------------------------------------------------

section_box(
    22, 100, 76, 9,
    "7 FDR-significant hematological traits",
    [
        "RBC, MCV, Hb, Hct, PLT, MPV and basophil %"
    ],
    GOLD_BG, GOLD
)

# Branch into reverse and multivariable MR
line(
    [60, 60, 29.5],
    [109, 111, 111]
)

line(
    [60, 90.5],
    [111, 111]
)

arrow(29.5, 111, 29.5, 113)
arrow(90.5, 111, 90.5, 113)

# ------------------------------------------------------------
# REVERSE MR
# ------------------------------------------------------------

section_box(
    1, 113, 57, 17,
    "Reverse Mendelian randomization",
    [
        "7 hematological traits → FT3",
        "51–202 instruments per trait",
        "Five MR estimators and sensitivity tests",
        "Steiger filtering and locus exclusion",
        "Iron, thyroid and pleiotropic loci"
    ],
    BLUE_BG, BLUE
)

# ------------------------------------------------------------
# MULTIVARIABLE MR
# ------------------------------------------------------------

section_box(
    62, 113, 57, 17,
    "Multivariable Mendelian randomization",
    [
        "FT3 + FT4 + TSH (primary model)",
        "FT3 + FT4; FT3 + TSH",
        "MVMR-IVW and MVMR-Qmin",
        "Conditional F; LDSC-informed covariance",
        "Egger, median and sensitivity analyses"
    ],
    GREEN_BG, GREEN
)

# ------------------------------------------------------------
# CAUSE
# ------------------------------------------------------------

arrow(29.5, 130, 29.5, 133)

section_box(
    1, 133, 57, 11,
    "Bidirectional CAUSE",
    [
        "FT3 ↔ RBC, Hb and Hct",
        "Causal model versus sharing model"
    ],
    PURPLE_BG, PURPLE
)

# ------------------------------------------------------------
# INTEGRATED INTERPRETATION
# ------------------------------------------------------------

arrow(90.5, 130, 90.5, 133)
arrow(58, 138.5, 62, 138.5)

section_box(
    62, 133, 57, 11,
    "Integrated interpretation",
    [
        "Direct effects and directionality",
        "Robustness to horizontal pleiotropy"
    ],
    GREY_BG, GREY
)

# ============================================================
# 05. EXPORT PUBLICATION FILES
# ============================================================

basename = "Figure_01_MR_Study_Design"

for ext in ["pdf", "svg", "png", "tiff"]:

    filename = OUT / f"{basename}.{ext}"

    options = {
        "dpi": 600,
        "facecolor": "white"
    }

    if ext == "tiff":
        options["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(filename, **options)

    print(
        f"Saved: {filename.name} "
        f"({filename.stat().st_size / 1024**2:.2f} MB)"
    )

plt.close(fig)

print("\n" + "=" * 65)
print("FIGURE 1 COMPLETED")
print("=" * 65)
print(f"Font: {FONT}")
print("Font size: 12 pt")
print("Figure dimensions: 12 × 14.5 inches")
print("Raster resolution: 600 DPI")
print(f"Output directory: {OUT}")
print("=" * 65)

