#!/usr/bin/env python3
"""Compose multi-panel figures and write tables."""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

import sys
sys.path.insert(0, "config")
from config import ROOT as DATA_ROOT, FIG_ROOT, VINA_BIN  # noqa: E402
ROOT = FIG_ROOT
PAN = ROOT / "panels"
COMP = ROOT / "composites"
PREV = ROOT / "previews"
TAB = ROOT / "tables"
SRC = DATA_ROOT / "06_figures"
for d in (PAN, COMP, PREV, TAB):
    d.mkdir(parents=True, exist_ok=True)

PAL = {"text": "#24363A"}

def load(path: Path) -> Image.Image:
    return Image.open(path).convert("RGBA")

def crop_bottom(im: Image.Image, frac: float = 0.06) -> Image.Image:
    w, h = im.size
    return im.crop((0, 0, w, int(h * (1 - frac))))

def add_tag(im: Image.Image, tag: str, pad: int = 8) -> Image.Image:
    out = im.copy()
    draw = ImageDraw.Draw(out)
    try:
        font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", size=max(28, im.size[1] // 28))
    except Exception:
        font = ImageFont.load_default()
    draw.text((pad, pad), tag, fill=PAL["text"], font=font)
    return out

def add_tag_band(im: Image.Image, tag: str, band: int = 64) -> Image.Image:
    im = im.convert("RGBA")
    out = Image.new("RGBA", (im.size[0], im.size[1] + band), "white")
    out.paste(im, (0, band), im)
    d = ImageDraw.Draw(out)
    font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", size=46)
    d.text((10, 4), tag, fill=PAL["text"], font=font)
    return out

def pad_border(im: Image.Image, p: int = 24) -> Image.Image:
    im = im.convert("RGB")
    out = Image.new("RGB", (im.size[0] + 2 * p, im.size[1] + 2 * p), "white")
    out.paste(im, (p, p))
    return out

def hstack(imgs, gap=20, bg="white"):
    imgs = [im.convert("RGBA") for im in imgs]
    h = max(im.size[1] for im in imgs)
    scaled = []
    for im in imgs:
        if im.size[1] != h:
            nw = int(im.size[0] * h / im.size[1])
            im = im.resize((nw, h), Image.Resampling.LANCZOS)
        scaled.append(im)
    w = sum(im.size[0] for im in scaled) + gap * (len(scaled) - 1)
    canvas = Image.new("RGBA", (w, h), bg)
    x = 0
    for im in scaled:
        canvas.paste(im, (x, 0), im)
        x += im.size[0] + gap
    return canvas

def vstack(imgs, gap=20, bg="white"):
    imgs = [im.convert("RGBA") for im in imgs]
    w = max(im.size[0] for im in imgs)
    scaled = []
    for im in imgs:
        if im.size[0] != w:
            nh = int(im.size[1] * w / im.size[0])
            im = im.resize((w, nh), Image.Resampling.LANCZOS)
        scaled.append(im)
    h = sum(im.size[1] for im in scaled) + gap * (len(scaled) - 1)
    canvas = Image.new("RGBA", (w, h), bg)
    y = 0
    for im in scaled:
        canvas.paste(im, (0, y), im)
        y += im.size[1] + gap
    return canvas

def save_fig(im: Image.Image, stem: str):
    rgb = pad_border(im)
    rgb.save(COMP / f"{stem}.png", dpi=(300, 300))
    rgb.save(PREV / f"{stem}_preview.png", dpi=(150, 150))
    fig = plt.figure(figsize=(rgb.size[0] / 300, rgb.size[1] / 300), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(np.asarray(rgb))
    ax.axis("off")
    fig.savefig(COMP / f"{stem}.pdf", dpi=300, bbox_inches="tight", pad_inches=0)
    plt.close(fig)
    print("saved", stem, rgb.size)

report = {"palette_source": "thesis 00_common_theme.R hex values", "figures": {}}

# Fig1 copy into composites if present
f1 = COMP / "Fig1_study_design.png"
report["figures"]["Fig1"] = {"path": str(f1), "panels": "flowchart from fig1_flowchart.py, bottom Integration banner removed"}

# Fig2
need2 = [
    PAN / "panel_Fig2a_cartilage_volcano.png",
    PAN / "panel_Fig2a_cartilage_heatmap.png",
    PAN / "panel_Fig2b_synovium_discovery_scatter.png",
    PAN / "panel_Fig2c_synovium_REML_pooled.png",
    PAN / "panel_Fig2d_cartilage_check_direction.png",
]
if all(p.exists() for p in need2):
    a = hstack([
        add_tag_band(load(need2[0]), "a"),
        add_tag_band(load(need2[1]), ""),
    ], gap=12)
    b = add_tag_band(load(need2[2]), "b")
    c = add_tag_band(load(need2[3]), "c")
    d = add_tag_band(load(need2[4]), "d")
    fig2 = vstack([a, hstack([b, c], gap=16), d], gap=16)
    save_fig(fig2, "Fig2_bulk_DEGs_cross_cohort")
    report["figures"]["Fig2"] = {
        "path": str(COMP / "Fig2_bulk_DEGs_cross_cohort.png"),
        "panels": "a volcano+heatmap; b synovium scatter; c REML pooled; d GSE117999 direction",
        "newly_drawn": [str(p.name) for p in need2],
    }
else:
    missing = [str(p.name) for p in need2 if not p.exists()]
    report["figures"]["Fig2"] = {"status": "incomplete", "missing": missing}

# Fig3
f34 = PAN / "panel_Fig3_4_cartilage_pathway_TF_activity.png"
f35 = PAN / "panel_Fig3_5_synovium_pathway_TF_activity.png"
if f34.exists() and f35.exists():
    fig3 = vstack([load(f34), load(f35)], gap=14)
    save_fig(fig3, "Fig3_pathway_TF_activity")
    report["figures"]["Fig3"] = {
        "path": str(COMP / "Fig3_pathway_TF_activity.png"),
        "panels": "a-c cartilage pathway/TF activity; d-f synovium pathway/TF activity; tags drawn in panels",
        "source": [str(f34), str(f35)],
    }

# Fig4
f36 = PAN / "panel_Fig4ab_cartilage_scRNA_overview.png"
f37 = SRC / "chapter3_results/png/Fig3-7_scRNA_cluster_tests_donor_expression.png"
f38 = SRC / "chapter3_results/png/Fig3-8_scRNA_pseudobulk_PROGENy_Hallmark.png"
f37 = PAN / "panel_Fig3_7_scRNA_cluster_tests_donor_expression.png"
f38 = PAN / "panel_Fig3_8_scRNA_pseudobulk_PROGENy_Hallmark.png"
parts4 = [load(p) for p in (f36, f37, f38)]
if parts4:
    save_fig(vstack(parts4, gap=14), "Fig4_cartilage_scRNA_localization")
    report["figures"]["Fig4"] = {
        "path": str(COMP / "Fig4_cartilage_scRNA_localization.png"),
        "panels": "a-f overview; g-i cluster tests and donor expression; j-m pseudobulk PROGENy/Hallmark",
        "overview": f36.exists(),
    }

# Fig5
syn = SRC / "scrna_synovium_20261217/png"
syn_panels = [
    ("a", PAN / "panel_GSE248453_synovium_UMAP_population_EN.png"),
    ("b", syn / "GSE248453_synovium_marker_dotplot_EN_20261217.png"),
    ("c", syn / "GSE248453_synovium_DEG55_donorPB_heatmap_EN_20261217.png"),
    ("d", syn / "GSE248453_synovium_DEGset_moduleScore_donor_EN_20261217.png"),
    ("e", PAN / "panel_GSE152805_synovium_UMAP_population_EN.png"),
    ("f", syn / "GSE152805_synovium_DEG55_donorPB_heatmap_EN_20261217.png"),
]
avail = [(t, load(p)) for t, p in syn_panels if p.exists()]
if len(avail) >= 4:
    tagged = [add_tag_band(im, t) for t, im in avail]
    rows = [hstack(tagged[i:i+2], gap=12) for i in range(0, len(tagged), 2)]
    save_fig(vstack(rows, gap=12), "Fig5_synovium_scRNA_localization")
    report["figures"]["Fig5"] = {
        "path": str(COMP / "Fig5_synovium_scRNA_localization.png"),
        "panels": [t for t, _ in avail],
        "source": "scrna_synovium_20261217 EN png",
    }

# Fig6
f39 = PAN / "panel_Fig6a_TCMSP_network_EN.png"
fnp6 = SRC / "netpharm_stage4_20261216/png/FigNP6_docking_affinity_heatmap_EN.png"
fnp7 = SRC / "netpharm_stage4_20261216/png/FigNP7_redock_RMSD_validation_EN.png"
prox_p = PAN / "panel_Fig6b_network_proximity_z.png"
prox_c = PAN / "panel_Fig6c_proxy_herb_sensitivity.png"
parts6 = []
if f39.exists():
    parts6.append(("a", load(f39)))
if prox_p.exists():
    parts6.append(("b", load(prox_p)))
if prox_c.exists():
    parts6.append(("c", load(prox_c)))
if fnp6.exists():
    parts6.append(("d", load(fnp6)))
if fnp7.exists():
    parts6.append(("e", load(fnp7)))
if parts6:
    tagged6 = [add_tag_band(im, t) for t, im in parts6]
    rows = [tagged6[0]]
    if len(tagged6) >= 3:
        rows.append(hstack(tagged6[1:3], gap=14))
    if len(tagged6) >= 5:
        rows.append(hstack(tagged6[3:5], gap=14))
    elif len(tagged6) == 4:
        rows.append(tagged6[3])
    save_fig(vstack(rows, gap=14), "Fig6_formula_proximity_docking")
    report["figures"]["Fig6"] = {
        "path": str(COMP / "Fig6_formula_proximity_docking.png"),
        "panels": [t for t, _ in parts6],
        "note": "No docking pose panel (PyMOL not installed). Panel a legend uses DEG wording.",
    }

# Tables
rows1 = [
    ["Dataset", "Tissue", "Platform", "OA n", "Control n", "Role"],
    ["GSE114007", "Cartilage", "RNA-seq (GPL11154, GPL18573)", "20", "18", "Discovery"],
    ["GSE117999", "Cartilage", "Agilent array (GPL20844)", "10", "10", "Replication-check"],
    ["GSE55457", "Synovium", "Affymetrix HG-U133A (GPL96)", "10", "10", "Discovery"],
    ["GSE55235", "Synovium", "Affymetrix HG-U133A (GPL96)", "10", "10", "Discovery"],
    ["GSE206848", "Synovium", "Affymetrix HG-U133 Plus 2.0 (GPL570)", "7", "7", "Replication-check"],
    ["GSE82107", "Synovium", "Affymetrix HG-U133 Plus 2.0 (GPL570)", "10", "7", "Replication-check"],
    ["GSE220243", "Cartilage (scRNA-seq)", "10x Genomics", "6 donors", "6 donors", "Donor-level localization"],
    ["GSE255460", "Cartilage (scRNA-seq)", "10x Genomics", "8 donors", "3 donors", "Donor-level localization"],
    ["GSE248453", "Synovium (scRNA-seq)", "10x Genomics", "8 donors", "0", "Descriptive localization (OA only)"],
    ["GSE152805", "Synovium (scRNA-seq)", "10x Genomics", "3 donors", "0", "Cross-check (OA only)"],
]
rows2 = [
    ["Disease gene set", "Overlap nodes", "n overlap genes", "Formula targets in network", "Disease genes in network", "Observed distance", "Null mean", "z", "Empirical P", "BH P (4 tests)", "BH P (8 tests)"],
    ["Cartilage up", "Kept", "40", "679", "629", "1.0015", "1.0311", "-2.65", "0.007", "0.028", "0.056"],
    ["Cartilage up", "Removed", "40", "639", "589", "1.1017", "1.0502", "4.09", "1", "1", "1"],
    ["Cartilage down", "Kept", "40", "679", "632", "1.0221", "1.0310", "-0.78", "0.244", "0.324", "0.488"],
    ["Cartilage down", "Removed", "40", "640", "593", "1.1156", "1.0492", "5.33", "1", "1", "1"],
    ["Synovium up", "Kept", "0", "679", "16", "1.8365", "1.8663", "-0.85", "0.174", "0.324", "0.488"],
    ["Synovium up", "Removed", "0", "679", "16", "1.8365", "1.8628", "-0.73", "0.218", "0.871", "0.488"],
    ["Synovium down", "Kept", "7", "679", "37", "1.5655", "1.5808", "-0.45", "0.324", "0.324", "0.518"],
    ["Synovium down", "Removed", "7", "673", "31", "1.7192", "1.7058", "0.43", "0.650", "1", "0.867"],
]

def write_xlsx(path, sheet, rows):
    wb = Workbook()
    ws = wb.active
    ws.title = sheet
    for i, row in enumerate(rows, 1):
        for j, val in enumerate(row, 1):
            cell = ws.cell(i, j, val)
            cell.font = Font(name="Arial", size=10, bold=(i == 1))
            cell.alignment = Alignment(wrap_text=True, vertical="center")
            if i == 1:
                cell.border = Border(top=Side(style="thin"), bottom=Side(style="thin"))
    wb.save(path)

def set_run_font(run, name="Times New Roman", size=10, bold=False):
    run.font.name = name
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    run.font.size = Pt(size)
    run.bold = bold

def write_docx_table(path, title, note, rows):
    doc = Document()
    section = doc.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.left_margin = Inches(0.7)
    section.right_margin = Inches(0.7)
    section.top_margin = Inches(0.8)
    section.bottom_margin = Inches(0.8)
    p = doc.add_paragraph()
    r = p.add_run(title)
    set_run_font(r, size=11, bold=True)
    table = doc.add_table(rows=len(rows), cols=len(rows[0]))
    table.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = table.cell(i, j)
            cell.text = ""
            para = cell.paragraphs[0]
            run = para.add_run(str(val))
            set_run_font(run, size=8, bold=(i == 0))
            para.alignment = WD_ALIGN_PARAGRAPH.CENTER
    np_ = doc.add_paragraph()
    nr = np_.add_run(note)
    set_run_font(nr, size=8)
    doc.save(path)

write_xlsx(TAB / "Table2_network_proximity_v2.xlsx", "Table2", rows2)
write_docx_table(
    TAB / "Table2_network_proximity_v2.docx",
    "Table 2. Network proximity between Dingtong Jianbu Decoction targets and tissue DEG sets on STRING.",
    "Proximity was tested by degree-matched permutation (N = 1000). Lower z indicates closer proximity. BH adjustment is reported within the four overlap-kept tests and across all eight tests.",
    rows2,
)

(ROOT / "build_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False))
print("compose+tables done")
print(json.dumps({k: list(v) if isinstance(v, dict) else v for k, v in report.items()}, indent=2)[:2500])
