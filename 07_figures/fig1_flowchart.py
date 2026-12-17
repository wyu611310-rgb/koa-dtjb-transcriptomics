#!/usr/bin/env python3
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

import sys
sys.path.insert(0, "config")
from config import ROOT, FIG_ROOT, VINA_BIN  # noqa: E402
OUT = FIG_ROOT
(OUT / "composites").mkdir(parents=True, exist_ok=True)
(OUT / "previews").mkdir(parents=True, exist_ok=True)

PAL = {
    "up": "#3A9A47", "down": "#2F78AE", "teal": "#349282", "aqua": "#58B8D1",
    "mint": "#6FCBCA", "sage": "#B2C2A6", "mintbg": "#E9F7E5", "icebg": "#EAF8FD",
    "text": "#24363A", "sub": "#56645F", "axis": "#7C8984", "deep": "#1F6B60",
}

fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=300)
ax.set_xlim(0, 100)
ax.set_ylim(5.5, 62)
ax.axis("off")
fig.patch.set_facecolor("white")
ax.set_facecolor("white")

def box(x, y, w, h, text, fc, ec=None, fontsize=7.2, weight="normal"):
    if ec is None:
        ec = PAL["teal"]
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.8",
                       facecolor=fc, edgecolor=ec, linewidth=1.05)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fontsize,
            color=PAL["text"], fontweight=weight, fontfamily="DejaVu Sans", linespacing=1.15)

def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color=PAL["axis"], lw=1.0, mutation_scale=9))

box(1.5, 54, 30, 6.2, "Bulk transcriptomes\nGEO cartilage and synovium", PAL["icebg"], fontsize=7.0, weight="bold")
box(35, 54, 30, 6.2, "Single-cell RNA-seq\nCartilage and synovium", PAL["mintbg"], fontsize=7.0, weight="bold")
box(68.5, 54, 30, 6.2, "Dingtong Jianbu Decoction\nTCMSP targets", PAL["mintbg"], fontsize=7.0, weight="bold")

streams = [
    (1.5, "Bulk tissue-stratified", PAL["down"], [
        "Cartilage discovery\nGSE114007",
        "Cartilage check\nGSE117999",
        "Synovium discovery\nGSE55457 / GSE55235",
        "Synovium meta-analysis\n+ GSE206848 / GSE82107",
        "GSVA / PROGENy /\nCollecTRI",
    ]),
    (26.5, "Cartilage scRNA", PAL["up"], [
        "GSE220243 and\nGSE255460",
        "Donor-level pseudobulk",
        "DEG localization\nto cell populations",
        "PROGENy / Hallmark\nin testable clusters",
    ]),
    (51.5, "Synovial scRNA", PAL["teal"], [
        "GSE248453 (primary)",
        "GSE152805 (cross-check)",
        "OA donors only",
        "Descriptive localization\nof synovium DEGs",
    ]),
    (76.5, "Formula network", PAL["deep"], [
        "425 compounds\n728 predicted targets",
        "Overlap with\ncartilage DEGs",
        "Network proximity\n(+ proxy-herb sensitivity)",
        "Docking (RMSD gate\n≤ 2 Å)",
    ]),
]

for x0, title, ec, steps in streams:
    box(x0, 45.5, 23, 5.2, title, "white", ec=ec, fontsize=7.3, weight="bold")
    y = 39.2
    for i, s in enumerate(steps):
        h = 5.6 if "\n" in s else 4.0
        box(x0, y - h + 4.0, 23, h, s, PAL["mintbg"] if i % 2 == 0 else PAL["icebg"],
            ec=PAL["sage"], fontsize=6.4)
        if i < len(steps) - 1:
            arrow(x0 + 11.5, y - h + 4.0, x0 + 12.125, y - h + 3.3)
        y = y - h - 0.7


arrow(16.5, 54, 13.0, 50.7)
arrow(50, 54, 38.0, 50.7)
arrow(50, 54, 63.0, 50.7)
arrow(83.5, 54, 88.0, 50.7)

for name in [
    OUT / "Fig1_study_design.png",
    OUT / "composites" / "Fig1_study_design.png",
    OUT / "previews" / "Fig1_preview.png",
]:
    fig.savefig(name, dpi=300 if "preview" not in name.name else 150, bbox_inches="tight", facecolor="white", pad_inches=0.08)
fig.savefig(OUT / "composites" / "Fig1_study_design.pdf", bbox_inches="tight", facecolor="white", pad_inches=0.08)
print("saved Fig1")
