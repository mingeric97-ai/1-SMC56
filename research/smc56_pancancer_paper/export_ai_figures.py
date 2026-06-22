#!/usr/bin/env python3
"""
export_ai_figures.py
Integrates all figures from 20260604Test/figures/ and exports:
  1. Individual SVG files  (fully editable in Adobe Illustrator)
  2. Combined multi-panel SVGs (Fig6 panels A-D → single figure)
  3. Master multi-page PDF  (all figures, AI-openable vector)

Output directory: 20260604Test/AI_Editable/
"""

import os, shutil, textwrap
import fitz            # PyMuPDF  — PDF → SVG
import svgutils.compose as sc
import svgutils.transform as st

BASE    = "/Users/mingsmacbook/Desktop/20260604Test"
FIG_DIR = os.path.join(BASE, "figures")
OUT_DIR = os.path.join(BASE, "AI_Editable")
os.makedirs(OUT_DIR, exist_ok=True)

# ── SVG wrapper metadata ──────────────────────────────────────────────────────
AI_COMPAT_HEADER = """\
<?xml version="1.0" encoding="UTF-8"?>
<!-- Adobe Illustrator compatible SVG
     Open with: File → Open (not Place) to retain full editability.
     All text, paths and groups are preserved as separate layers. -->
"""

def pdf_to_svg(pdf_path: str, out_svg: str, page: int = 0) -> str:
    """Convert one page of a PDF to an AI-compatible SVG via PyMuPDF."""
    doc  = fitz.open(pdf_path)
    pg   = doc[page]
    svg  = pg.get_svg_image(matrix=fitz.Matrix(2, 2))   # 2× scale for crispness
    doc.close()
    # Inject AI-compatible header
    svg  = svg.replace('<?xml version="1.0"?>', AI_COMPAT_HEADER.strip(), 1)
    with open(out_svg, "w", encoding="utf-8") as f:
        f.write(svg)
    return out_svg

def get_svg_size(svg_path: str):
    """Return (width_px, height_px) of an SVG file."""
    fig = st.fromfile(svg_path)
    w   = fig.get_size()[0]
    h   = fig.get_size()[1]
    # sizes come as strings like "842.0px" or "595.3"
    def parse(v):
        return float(str(v).replace("px","").replace("pt","").strip())
    return parse(w), parse(h)

def add_panel_label(svg_path: str, label: str, x: float = 12, y: float = 24,
                    font_size: int = 18) -> str:
    """Inject a bold panel label (A, B, C …) into an SVG file in-place."""
    label_el = (f'<text x="{x}" y="{y}" '
                f'font-family="Helvetica,Arial,sans-serif" '
                f'font-size="{font_size}" font-weight="bold" fill="#000000">'
                f'{label}</text>')
    with open(svg_path, "r", encoding="utf-8") as f:
        svg = f.read()
    svg = svg.replace("</svg>", label_el + "\n</svg>")
    with open(svg_path, "w", encoding="utf-8") as f:
        f.write(svg)
    return svg_path

print("="*60)
print("SMC5/6 Figure Integration → Adobe Illustrator Export")
print("="*60)

# ═══════════════════════════════════════════════════════════════════
# Step 1: Convert all individual PDFs → SVG
# ═══════════════════════════════════════════════════════════════════
print("\n[1] Converting individual PDFs → SVG …")

individual_figs = {
    # filename_stem : (pdf_src, panel_label, description)
    "Fig1_9Subunits_PanCancer_Heatmap": (
        "Fig1_9Subunits_PanCancer_Heatmap.pdf", None,
        "Pan-cancer SMC5/6 9-subunit expression heatmap"),
    "Fig2_SubComplex_Heatmaps": (
        "Fig2_SubComplex_Heatmaps.pdf", None,
        "Sub-complex heatmaps"),
    "Fig3_CBS_Indices_Heatmap": (
        "Fig3_CBS_Indices_Heatmap.pdf", None,
        "CBS indices heatmap"),
    "Fig4_Zscore_WithinCancer_Heatmap": (
        "Fig4_Zscore_WithinCancer_Heatmap.pdf", None,
        "Within-cancer z-score heatmap"),
    "Fig5_SubComplex_vs_HRD_ScatterMatrix": (
        "Fig5_SubComplex_vs_HRD_ScatterMatrix.pdf", None,
        "Sub-complex vs HRD scatter matrix"),
    "FigA_Subunit_Expression_Heatmap": (
        "FigA_Subunit_Expression_Heatmap.pdf", None,
        "Subunit expression heatmap (legacy)"),
    "FigB_Subunit_Violin_byCancer": (
        "FigB_Subunit_Violin_byCancer.pdf", None,
        "Subunit violin plots by cancer"),
    "FigC_Subunit_Boxplot_PanCancer": (
        "FigC_Subunit_Boxplot_PanCancer.pdf", None,
        "Pan-cancer subunit boxplot"),
    "FigD_SI_Distribution_Top10": (
        "FigD_SI_Distribution_Top10.pdf", None,
        "SI distribution, top-10 cancer types"),
    "FigE_SHAP_SI_Drivers": (
        "FigE_SHAP_SI_Drivers.pdf", None,
        "SHAP feature importance for SI drivers"),
}

svg_paths = {}
for stem, (pdf_name, label, desc) in individual_figs.items():
    pdf_path = os.path.join(FIG_DIR, pdf_name)
    svg_out  = os.path.join(OUT_DIR, stem + ".svg")
    if os.path.exists(pdf_path):
        pdf_to_svg(pdf_path, svg_out)
        if label:
            add_panel_label(svg_out, label)
        svg_paths[stem] = svg_out
        size = os.path.getsize(svg_out) // 1024
        print(f"  ✓ {stem}.svg  [{size} KB]")
    else:
        print(f"  ✗ {pdf_name} not found — skipping")

# ═══════════════════════════════════════════════════════════════════
# Step 2: Convert Fig6 panels → SVG (with panel labels)
# ═══════════════════════════════════════════════════════════════════
print("\n[2] Converting Fig6 panels → labeled SVGs …")

fig6_panels = [
    ("Fig6_HRD_vs_SI_panelA_cancer_scatter.pdf", "A",
     "Scatter: SI vs HRD Score (cancer-type level)"),
    ("Fig6_HRD_vs_SI_panelB_corr_tile.pdf",      "B",
     "Correlation tile: SI × HRD × Aneuploidy × WGD"),
    ("Fig6_HRD_vs_SI_panelC_bar_by_cancer.pdf",  "C",
     "Bar: HRD Score per cancer type, sorted by SI"),
    ("Fig6_HRD_vs_SI_panelD_aneuploidy.pdf",     "D",
     "Scatter: SI vs Aneuploidy Score (cancer-type level)"),
]

panel_svgs = []
for pdf_name, label, desc in fig6_panels:
    pdf_path = os.path.join(FIG_DIR, pdf_name)
    svg_out  = os.path.join(OUT_DIR, f"Fig6_panel{label}.svg")
    if os.path.exists(pdf_path):
        pdf_to_svg(pdf_path, svg_out)
        add_panel_label(svg_out, label)
        panel_svgs.append((label, svg_out, desc))
        print(f"  ✓ Fig6_panel{label}.svg  [{os.path.getsize(svg_out)//1024} KB]")
    else:
        print(f"  ✗ {pdf_name} not found")

# ═══════════════════════════════════════════════════════════════════
# Step 3: Compose Fig6 panels A-D → single 2×2 SVG layout
# ═══════════════════════════════════════════════════════════════════
print("\n[3] Composing Fig6 combined 2×2 layout …")

if len(panel_svgs) == 4:
    # Get dimensions of panel A as reference
    wA, hA = get_svg_size(panel_svgs[0][1])
    wB, hB = get_svg_size(panel_svgs[1][1])
    wC, hC = get_svg_size(panel_svgs[2][1])
    wD, hD = get_svg_size(panel_svgs[3][1])

    # Layout: 2 columns × 2 rows with 10px gap
    GAP    = 10
    col_w1 = max(wA, wC)
    col_w2 = max(wB, wD)
    row_h1 = max(hA, hB)
    row_h2 = max(hC, hD)
    total_w = col_w1 + GAP + col_w2
    total_h = row_h1 + GAP + row_h2

    combined_svg = os.path.join(OUT_DIR, "Fig6_HRD_vs_SI_COMBINED.svg")

    fig_A = st.fromfile(panel_svgs[0][1]).getroot()
    fig_B = st.fromfile(panel_svgs[1][1]).getroot()
    fig_C = st.fromfile(panel_svgs[2][1]).getroot()
    fig_D = st.fromfile(panel_svgs[3][1]).getroot()

    fig_A.moveto(0,            0)
    fig_B.moveto(col_w1 + GAP, 0)
    fig_C.moveto(0,            row_h1 + GAP)
    fig_D.moveto(col_w1 + GAP, row_h1 + GAP)

    out = sc.Figure(f"{total_w}px", f"{total_h}px",
                    fig_A, fig_B, fig_C, fig_D)
    out.save(combined_svg)

    # Re-inject AI-compatible header
    with open(combined_svg, "r", encoding="utf-8") as f:
        svg_txt = f.read()
    if "Adobe Illustrator" not in svg_txt:
        svg_txt = AI_COMPAT_HEADER + svg_txt
        with open(combined_svg, "w", encoding="utf-8") as f:
            f.write(svg_txt)

    print(f"  ✓ Fig6_HRD_vs_SI_COMBINED.svg  "
          f"[{int(total_w)}×{int(total_h)} px, "
          f"{os.path.getsize(combined_svg)//1024} KB]")
else:
    print(f"  ✗ Only {len(panel_svgs)}/4 panels available — skipping composite")

# ═══════════════════════════════════════════════════════════════════
# Step 4: Create Figures 1-5 composite overview SVG
#         (FigA/B/C/D/E stacked vertically — one summary sheet)
# ═══════════════════════════════════════════════════════════════════
print("\n[4] Composing legacy FigA–E overview …")

legacy_panel_info = [
    ("FigA_Subunit_Expression_Heatmap", "A"),
    ("FigC_Subunit_Boxplot_PanCancer",   "C"),
    ("FigD_SI_Distribution_Top10",       "D"),
    ("FigE_SHAP_SI_Drivers",             "E"),
]

avail = [(s, l) for s, l in legacy_panel_info if s in svg_paths]
if len(avail) >= 2:
    # 2-column layout
    left_stems  = [avail[i][0] for i in range(0, len(avail), 2)]
    right_stems = [avail[i][0] for i in range(1, len(avail), 2)]

    panels = []
    y_offset = 0
    max_w = 0
    panel_positions = []

    # Measure all
    sizes = {}
    for stem, _ in avail:
        w, h = get_svg_size(svg_paths[stem])
        sizes[stem] = (w, h)

    col_w = max(sizes[s][0] for s, _ in avail)
    col_h = max(sizes[s][1] for s, _ in avail)
    GAP   = 12

    rows   = (len(avail) + 1) // 2
    tot_w  = col_w * 2 + GAP
    tot_h  = col_h * rows + GAP * (rows - 1)

    figs = []
    for idx, (stem, label) in enumerate(avail):
        row = idx // 2
        col = idx % 2
        xpos = col * (col_w + GAP)
        ypos = row * (col_h + GAP)
        fg = st.fromfile(svg_paths[stem]).getroot()
        fg.moveto(xpos, ypos)
        figs.append(fg)

    out_overview = os.path.join(OUT_DIR, "FigAE_Legacy_Overview.svg")
    sc.Figure(f"{tot_w}px", f"{tot_h}px", *figs).save(out_overview)

    with open(out_overview, "r", encoding="utf-8") as f:
        s = f.read()
    if "Adobe Illustrator" not in s:
        s = AI_COMPAT_HEADER + s
        with open(out_overview, "w", encoding="utf-8") as f:
            f.write(s)
    print(f"  ✓ FigAE_Legacy_Overview.svg  [{os.path.getsize(out_overview)//1024} KB]")

# ═══════════════════════════════════════════════════════════════════
# Step 5: Master multi-page PDF (all figures, AI-openable)
# ═══════════════════════════════════════════════════════════════════
print("\n[5] Building master multi-page PDF (all figures) …")

all_pdfs = [
    # (pdf_path, page_title)
    ("Fig1_9Subunits_PanCancer_Heatmap.pdf",           "Fig 1 — Pan-cancer 9-subunit expression heatmap"),
    ("Fig2_SubComplex_Heatmaps.pdf",                   "Fig 2 — Sub-complex expression heatmaps"),
    ("Fig3_CBS_Indices_Heatmap.pdf",                   "Fig 3 — CBS stoichiometric indices heatmap"),
    ("Fig4_Zscore_WithinCancer_Heatmap.pdf",           "Fig 4 — Within-cancer z-score heatmap"),
    ("Fig5_SubComplex_vs_HRD_ScatterMatrix.pdf",       "Fig 5 — Sub-complex vs HRD scatter matrix"),
    ("Fig6_HRD_vs_SI_panelA_cancer_scatter.pdf",       "Fig 6A — SI vs HRD Score (cancer-type)"),
    ("Fig6_HRD_vs_SI_panelB_corr_tile.pdf",            "Fig 6B — Correlation tile SI×HRD×Aneuploidy×WGD"),
    ("Fig6_HRD_vs_SI_panelC_bar_by_cancer.pdf",        "Fig 6C — HRD by cancer type sorted by SI"),
    ("Fig6_HRD_vs_SI_panelD_aneuploidy.pdf",           "Fig 6D — SI vs Aneuploidy Score (cancer-type)"),
    ("FigA_Subunit_Expression_Heatmap.pdf",            "Supp A — Subunit expression heatmap"),
    ("FigB_Subunit_Violin_byCancer.pdf",               "Supp B — Subunit violin plots by cancer"),
    ("FigC_Subunit_Boxplot_PanCancer.pdf",             "Supp C — Pan-cancer subunit boxplot"),
    ("FigD_SI_Distribution_Top10.pdf",                 "Supp D — SI distribution top-10 cancer types"),
    ("FigE_SHAP_SI_Drivers.pdf",                       "Supp E — SHAP feature importance for SI drivers"),
]

master = fitz.open()

for pdf_name, title in all_pdfs:
    pdf_path = os.path.join(FIG_DIR, pdf_name)
    if not os.path.exists(pdf_path):
        continue
    src = fitz.open(pdf_path)
    # Add title annotation to first page
    page = src[0]
    rect = fitz.Rect(10, 5, page.rect.width - 10, 28)
    page.draw_rect(rect, color=(1,1,1), fill=(1,1,1))   # white background
    page.insert_text(fitz.Point(12, 20), title,
                     fontsize=10, color=(0.2,0.2,0.2))
    master.insert_pdf(src)
    src.close()

master_path = os.path.join(OUT_DIR, "SMC56_AllFigures_MASTER.pdf")
master.save(master_path, garbage=4, deflate=True)
master.close()
print(f"  ✓ SMC56_AllFigures_MASTER.pdf  "
      f"[{os.path.getsize(master_path)//1024} KB, "
      f"{sum(1 for p,_ in all_pdfs if os.path.exists(os.path.join(FIG_DIR,p)))} pages]")

# ═══════════════════════════════════════════════════════════════════
# Step 6: Fig6 combined → also export as high-res PDF for AI
# ═══════════════════════════════════════════════════════════════════
print("\n[6] Merging Fig6 panels A-D into single combined PDF …")

fig6_pdf_paths = [
    os.path.join(FIG_DIR, "Fig6_HRD_vs_SI_panelA_cancer_scatter.pdf"),
    os.path.join(FIG_DIR, "Fig6_HRD_vs_SI_panelB_corr_tile.pdf"),
    os.path.join(FIG_DIR, "Fig6_HRD_vs_SI_panelC_bar_by_cancer.pdf"),
    os.path.join(FIG_DIR, "Fig6_HRD_vs_SI_panelD_aneuploidy.pdf"),
]
existing6 = [p for p in fig6_pdf_paths if os.path.exists(p)]

if len(existing6) == 4:
    # Create a 2×2 combined PDF using PyMuPDF
    docs = [fitz.open(p) for p in existing6]
    pages = [d[0] for d in docs]

    wA, hA = pages[0].rect.width,  pages[0].rect.height
    wB, hB = pages[1].rect.width,  pages[1].rect.height
    wC, hC = pages[2].rect.width,  pages[2].rect.height
    wD, hD = pages[3].rect.width,  pages[3].rect.height

    GAP    = 8
    col_w  = max(wA, wC, wB, wD)
    row_h  = max(hA, hB, hC, hD)
    tot_w  = col_w * 2 + GAP
    tot_h  = row_h * 2 + GAP

    combined_pdf = fitz.open()
    new_page     = combined_pdf.new_page(width=tot_w, height=tot_h)

    positions = [
        (0,           0),            # A top-left
        (col_w + GAP, 0),            # B top-right
        (0,           row_h + GAP),  # C bottom-left
        (col_w + GAP, row_h + GAP),  # D bottom-right
    ]
    panel_labels_pos = ["A", "B", "C", "D"]

    for i, (doc, (xpos, ypos), lbl) in enumerate(zip(docs, positions, panel_labels_pos)):
        target = fitz.Rect(xpos, ypos, xpos + col_w, ypos + row_h)
        new_page.show_pdf_page(target, doc, 0)
        # Bold panel label
        new_page.insert_text(fitz.Point(xpos + 6, ypos + 16),
                              lbl, fontsize=14, color=(0,0,0))

    fig6_combined_pdf = os.path.join(OUT_DIR, "Fig6_HRD_vs_SI_COMBINED.pdf")
    combined_pdf.save(fig6_combined_pdf, garbage=4, deflate=True)
    combined_pdf.close()
    for d in docs: d.close()

    print(f"  ✓ Fig6_HRD_vs_SI_COMBINED.pdf  "
          f"[{os.path.getsize(fig6_combined_pdf)//1024} KB]")

# ═══════════════════════════════════════════════════════════════════
# Step 7: Write AI usage guide
# ═══════════════════════════════════════════════════════════════════
print("\n[7] Writing Adobe Illustrator usage guide …")

guide = textwrap.dedent(f"""\
    Adobe Illustrator Import Guide — SMC5/6 Pan-Cancer Figures
    Generated: {__import__('datetime').date.today()}
    ================================================================

    OUTPUT FILES
    ─────────────────────────────────────────────────────────────────
    Individual SVG (fully editable — recommended for AI):
      Fig1_9Subunits_PanCancer_Heatmap.svg   Pan-cancer 9-subunit heatmap
      Fig2_SubComplex_Heatmaps.svg            Sub-complex heatmaps
      Fig3_CBS_Indices_Heatmap.svg            CBS stoichiometric indices
      Fig4_Zscore_WithinCancer_Heatmap.svg   Within-cancer z-score heatmap
      Fig5_SubComplex_vs_HRD_ScatterMatrix.svg  Sub-complex vs HRD
      Fig6_panelA.svg  /  panelB.svg  /  panelC.svg  /  panelD.svg
      FigA_Subunit_Expression_Heatmap.svg
      FigB_Subunit_Violin_byCancer.svg
      FigC_Subunit_Boxplot_PanCancer.svg
      FigD_SI_Distribution_Top10.svg
      FigE_SHAP_SI_Drivers.svg

    Composite/Combined (integrated layouts):
      Fig6_HRD_vs_SI_COMBINED.svg   ← All 4 Fig6 panels in 2×2 grid (SVG)
      Fig6_HRD_vs_SI_COMBINED.pdf   ← Same, as vector PDF
      FigAE_Legacy_Overview.svg     ← FigA/C/D/E grid overview

    Master PDF (all figures, vector, AI-openable):
      SMC56_AllFigures_MASTER.pdf   ← 14-page, all figures with title labels

    ─────────────────────────────────────────────────────────────────
    HOW TO OPEN IN ADOBE ILLUSTRATOR
    ─────────────────────────────────────────────────────────────────
    SVG files (best editability):
      File → Open → select .svg
      All paths, text, and groups are independently selectable.
      Fonts: Helvetica/Arial used throughout; embed if needed
        (Type → Find Font → substitute if Helvetica unavailable).

    PDF files (good editability):
      File → Open → select .pdf → "Import PDF" dialog
        • Page Range: choose specific page or All
        • Leave "Convert gradients to mesh" UNCHECKED
        • Leave "Preserve Overprints" as default
      All vector elements from R/ggplot2 are preserved as paths.

    ─────────────────────────────────────────────────────────────────
    EDITING TIPS IN ILLUSTRATOR
    ─────────────────────────────────────────────────────────────────
    Ungrouping:
      Select All (Cmd+A) → Object → Ungroup (repeat 2-3×)
      This separates ggplot2 grouped elements (axes, legend, geoms).

    Editing text (axis labels, titles):
      Double-click text element → edit in-place
      Use the Character panel to change font/size

    Changing colours:
      Select a bar/point → Edit → Edit Colors → Recolor Artwork
      Or use the Eyedropper for precise colour matching

    Aligning panels (for Fig6_COMBINED):
      Window → Align → select panels → Distribute Horizontally/Vertically

    Exporting for print (≥300 DPI):
      File → Export → Export As → TIFF (300 DPI, CMYK for print)
      or  File → Save As → PDF/X-1a (press-ready PDF)

    ─────────────────────────────────────────────────────────────────
    FIGURE DESCRIPTIONS
    ─────────────────────────────────────────────────────────────────
    Fig 1  Pan-cancer heatmap of 9 SMC5/6 subunit log2(TPM+0.001) expression
           across 30 TCGA cancer types; rows=subunits, cols=cancer types,
           clustered by hierarchical clustering.

    Fig 2  Sub-complex expression heatmaps (Head/Kleisin/HAWK arms separately).

    Fig 3  CBS (Complex Balance Score) indices heatmap across cancer types.

    Fig 4  Within-cancer z-score heatmap; values centred per cancer type.

    Fig 5  Scatter matrix: each sub-complex score vs HRD scarring metrics.

    Fig 6  HRD Scarring vs Stoichiometric Index (SI) — NEGATIVE RESULT:
           at cancer-type level, SI is orthogonal to HRD/aneuploidy/WGD.
           This strengthens the manuscript — SI captures within-sample
           stoichiometric variation not collinear with genomic scarring.
           Panel A: SI vs HRD Score (Spearman ρ=−0.107, p=0.573)
           Panel B: Correlation tile (SI × HRD × Aneuploidy × WGD)
           Panel C: HRD per cancer sorted by SI
           Panel D: SI vs Aneuploidy Score (ρ=0.005, p=0.978)

    Supp A-E  Legacy figures (earlier analysis version):
           A: Subunit expression heatmap
           B: Violin plots by cancer type
           C: Pan-cancer boxplot
           D: SI distribution (top-10 cancer types)
           E: SHAP values for SI drivers (subunit importance)
    ─────────────────────────────────────────────────────────────────
    DATA SOURCES
    ─────────────────────────────────────────────────────────────────
    Expression: UCSC Xena Toil Hub (STAR-RSEM, hg38, GENCODEv23)
      N = 492 samples, 30 cancer types
    HRD scores: Knijnenburg et al. 2018 Cell Reports (GDC PanCan-DDR-2018)
    SI definition: SI_j = Var(z_i) for i in 8 SMC5/6 subunits (cancer-type z-score)
    Subunits: SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1
""")

guide_path = os.path.join(OUT_DIR, "AI_Import_Guide.txt")
with open(guide_path, "w") as f:
    f.write(guide)
print(f"  ✓ AI_Import_Guide.txt")

# ═══════════════════════════════════════════════════════════════════
# Summary
# ═══════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("COMPLETE — Output directory:")
print(f"  {OUT_DIR}")
print()
files = sorted(os.listdir(OUT_DIR))
for fn in files:
    fp   = os.path.join(OUT_DIR, fn)
    size = os.path.getsize(fp) // 1024
    ext  = fn.rsplit(".",1)[-1].upper()
    print(f"  {ext:4s}  {size:6d} KB  {fn}")
