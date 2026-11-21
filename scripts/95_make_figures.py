"""Main figures and Table 1 of the manuscript. Functions and command-line keys: figure1 (1) = Figure 1, figure2 (2) = Figure 2, figure4 (4) = Figure 3 (replication),
figure3 (3) = Figure 4 (coverage), figure6 (6) = Figure 5 (coupling), figure5 (5) = Figure S7 (metabolome), table1 (T) = Table 1.
Every number is read from the analysis outputs (out/ and out/figures/data/, the latter written by 94_export_figure_data.R); nothing is typed in by hand.
Outputs: out/figures/<figure> (.pdf; .png and .tiff at 600 dpi; figure number printed on each image), out/figures/source_data/<figure><panel>.csv, out/figures/Table1.csv, .md and .docx.
Colour carries one meaning throughout: blue = epicardial fat, orange = myocardium. Exposure and significance are carried by marker shape and fill.
"""
import os, re, csv, importlib.util, numpy as np, pandas as pd, openpyxl
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from PIL import Image
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__)); import sys; sys.path.insert(0, HERE); from config import OUT_DIR, FIG_DIR, MANIFEST_XLSX, FIGURE_ASSETS
OUT = OUT_DIR; F = FIG_DIR; FD = os.path.join(F, "data"); SD = os.path.join(F, "source_data")
os.makedirs(SD, exist_ok=True)
EAT, MYO, INK, INK2, MUTED, GRID, AXIS = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "legend.frameon": False, "legend.fontsize": 6.5, "axes.titlesize": 7.5, "axes.titleweight": "bold", "axes.titlecolor": INK, "figure.dpi": 150})
NAMES = {"INFLAMMATORY_RESPONSE": "Inflammatory response", "TNFA_SIGNALING_VIA_NFKB": "TNF-α signalling", "IL6_JAK_STAT3_SIGNALING": "IL-6/JAK/STAT3", "INTERFERON_GAMMA_RESPONSE": "Interferon-γ response", "INTERFERON_ALPHA_RESPONSE": "Interferon-α response",
         "COMPLEMENT": "Complement", "EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT", "TGF_BETA_SIGNALING": "TGF-β signalling", "OXIDATIVE_PHOSPHORYLATION": "Oxidative phosphorylation", "ADIPOGENESIS": "Adipogenesis", "FATTY_ACID_METABOLISM": "Fatty-acid metabolism",
         "FIBROSIS_curated": "Fibrosis genes", "ELECTRICAL_curated": "Cardiac electrical genes", "Macrophage_markers": "Macrophage markers", "Tcell_markers": "T-cell markers", "Fibroblast_markers": "Fibroblast markers"}

def panel(ax, letter, x=-0.02, y=1.04): ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", color=INK, ha="right", va="bottom")
MIN_PT, MAX_W = 7.0, 7.0   # no text below 7 pt at print size; composites at most 7.0 in (178 mm, the widest a Wiley page prints)
def finalize(fig, min_pt=MIN_PT, max_w=MAX_W):
    """Raise every text below min_pt to min_pt, then (composites with a panel grid) arrange the panels at the print width, or (others) narrow the canvas until the saved (tight) figure is at most max_w inches wide.
    Text keeps its point size when the canvas narrows, so the printed figure is never scaled down below min_pt."""
    import matplotlib.text as mtext
    for t in fig.findobj(mtext.Text):
        if t.get_text().strip() and t.get_fontsize() < min_pt: t.set_fontsize(min_pt)
    for ax in fig.axes:   # tick labels are re-created at draw time from the stored tick settings, so raise those too
        for axis, nm in ((ax.xaxis, "x"), (ax.yaxis, "y")):
            for which, kw in (("major", axis._major_tick_kw), ("minor", axis._minor_tick_kw)):
                ls = kw.get("labelsize")
                if isinstance(ls, (int, float)) and ls < min_pt: ax.tick_params(axis=nm, which=which, labelsize=min_pt)
    if max_w and getattr(fig, "_layout", None): arrange(fig, **fig._layout); return   # the arranged grid already fits the print width
    if max_w:
        for _ in range(8):
            bb = fig.get_tightbbox(fig.canvas.get_renderer()); W = bb.width + 0.16
            if W <= max_w + 0.005: break
            w, h = fig.get_size_inches(); fig.set_size_inches(w - (W - max_w) * 1.02, h)
GUT_X, GUT_Y, LET_W, TOP = 0.25, 0.3, 0.2, 0.3   # inches between panel columns and rows, letter gutter at the left of each panel, band above the panels for the figure number
def is_letter(t): return len(t.get_text()) == 1 and t.get_text().isupper() and t.get_fontweight() in ("bold", 700) and t.get_fontsize() >= 9
def panel_groups(fig):
    """Axes of each panel: from an axes carrying a panel letter to the next one, in creation order (unless the figure lists them in fig._groups)."""
    if getattr(fig, "_groups", None): return fig._groups
    G, cur, pre = {}, None, []
    for a in fig.axes:
        if not a.get_visible(): continue
        for t in a.texts:
            if is_letter(t): cur = t.get_text()
        if cur is None: pre.append(a)
        else: G.setdefault(cur, []).append(a)
    if G: G[next(iter(G))][:0] = pre
    return G
def outside(axs, f, R):
    """Room (inches) a panel needs left, right, below and above its frame f: axis labels and tick labels, titles, legends and texts that lie wholly on that side.
    Items that straddle the frame on an axis (a legend centred under the plot, a long title) move with the frame and are not counted on that axis."""
    import matplotlib.text as mtext
    items = []
    for a in axs:
        for ax_ in (a.xaxis, a.yaxis):
            if a.axison and ax_.get_visible(): items.append(ax_.get_tightbbox(R))
        items += [mtext.Text.get_window_extent(t, R) for t in [a.title, a._left_title, a._right_title] + list(a.texts) if t.get_visible() and t.get_text().strip() and not is_letter(t)]
        if a.get_legend() is not None and a.get_legend().get_visible(): items.append(a.get_legend().get_window_extent(R))
    L = Rr = B = T = 0.0
    for bb in items:
        if bb is None or bb.width <= 0: continue
        if bb.x1 <= f.x0 + 3: L = max(L, f.x0 - bb.x0)
        elif bb.x0 >= f.x1 - 3: Rr = max(Rr, bb.x1 - f.x1)
        if bb.y1 <= f.y0 + 3: B = max(B, f.y0 - bb.y0)
        elif bb.y0 >= f.y1 - 3: T = max(T, bb.y1 - f.y1)
    d = axs[0].figure.dpi; return L / d, Rr / d, B / d, T / d
def arrange(fig, cols, rows, panels, groups=None):
    """Panels of a composite sit on one grid. cols/rows: relative widths/heights; panels: letter -> (first row, end row, first column, end column).
    Column widths: the label room the column's panels need, plus the remaining width shared in the ratio cols (rows likewise). The canvas is set to the full print width. Every panel occupies its whole cell: its leftmost label starts at the cell's left edge (after the letter gutter), panels ending in
    the same column share the right edge of their plot frame, and panels in the same row share the top and bottom edges of their plot frames (so x axes line up); tick labels, axis labels, titles and legends sit outside the frame
    in the room left for them, and panels are separated by fixed gutters. Diagram and photograph panels (no plotted axes) fill their cell. The panel letter sits at the cell's top left."""
    from matplotlib.transforms import Bbox
    W, H = MAX_W - 0.16, fig.get_size_inches()[1]; fig.set_size_inches(W, H)
    if groups: fig._groups = groups
    G = panel_groups(fig); fig._groups = G
    letters = {k: next(t for a in v for t in a.texts if is_letter(t)) for k, v in G.items()}
    plotted = {k: any(a.axison and not a.images for a in G[k]) for k in G}
    for t in letters.values(): t.set_visible(False)
    ml = mr = mb = mt = 0.0   # extra margins for anything that overhangs the canvas (a wide legend or title moves with its frame and is not counted as label room)
    for _outer in range(8):
      for _ in range(8):
        fig.canvas.draw(); R = fig.canvas.get_renderer(); d = fig.dpi
        oframe = lambda k: getattr(fig, "_orig_frames", False) and not plotted[k] and any(a.images for a in G[k])   # photograph panels sized by their allotted boxes, the images then fit inside (aspect kept, centred)
        fr = {k: Bbox.union([a.get_position(original=True).transformed(fig.transFigure) if oframe(k) else a.get_window_extent(R) for a in G[k]]) for k in G}
        deco = {k: outside(G[k], fr[k], R) for k in G}   # left, right, bottom, top
        mx = lambda i, j, v: max([deco[k][i] for k in G if plotted[k] and panels[k][j] == v] or [0])
        # column widths and row heights: first the room each column's (row's) labels need, then the rest shared by cols / rows as plot space
        need = lambda n, j0, j1, i0, i1: np.array([sum(max([deco[k][i] for k in G if panels[k][j0] == c and panels[k][j1] == c + 1] or [0]) for i in (i0, i1)) for c in range(n)])
        nc, nr = need(len(cols), 2, 3, 0, 1) + LET_W, need(len(rows), 0, 1, 2, 3)
        cw = nc + max(W - ml - mr - GUT_X * (len(cols) - 1) - nc.sum(), 0.5) * np.asarray(cols, float) / sum(cols); xs = ml + np.concatenate([[0], np.cumsum(cw + GUT_X)])[:-1]
        rh = nr + max(H - TOP - mt - mb - GUT_Y * (len(rows) - 1) - nr.sum(), 0.5) * np.asarray(rows, float) / sum(rows); ys = H - TOP - mt - np.concatenate([[0], np.cumsum(rh + GUT_Y)])[:-1]   # row tops
        cell = {k: (xs[c0], xs[c1 - 1] + cw[c1 - 1], ys[r1 - 1] - rh[r1 - 1], ys[r0]) for k, (r0, r1, c0, c1) in panels.items()}   # x0, x1, y0, y1 in inches
        moved = 0
        for k, axs in G.items():
            r0, r1, c0, c1 = panels[k]; x0, x1, y0, y1 = cell[k]; x0 += LET_W
            if plotted[k]: tx0, tx1, ty0, ty1 = x0 + deco[k][0], x1 - mx(1, 3, c1), y0 + mx(2, 1, r1), y1 - mx(3, 0, r0)   # left: labels start at the cell edge; right, top, bottom: frames shared along the column / row
            else: tx0, tx1, ty0, ty1 = x0 + deco[k][0], x1 - deco[k][1], y0 + deco[k][2], y1 - deco[k][3]
            f = fr[k]; fx0, fx1, fy0, fy1 = f.x0 / d, f.x1 / d, f.y0 / d, f.y1 / d
            sx, sy = (tx1 - tx0) / (fx1 - fx0), (ty1 - ty0) / (fy1 - fy0); moved = max(moved, abs(tx0 - fx0), abs(tx1 - fx1), abs(ty0 - fy0), abs(ty1 - fy1))
            for a in axs:
                p = a.get_position(original=True); px0, py0 = p.x0 * W, p.y0 * H
                nx0, ny0 = tx0 + (px0 - fx0) * sx, ty0 + (py0 - fy0) * sy
                a.set_position([nx0 / W, ny0 / H, p.width * W * sx / W, p.height * H * sy / H], which="both")
        if moved < 0.005: break
      fig.canvas.draw(); tb = fig.get_tightbbox(fig.canvas.get_renderer())   # inches
      over = (max(0, -tb.x0), max(0, tb.x1 - W), max(0, -tb.y0), max(0, tb.y1 - (H - TOP + 0.02)))
      if max(over) < 0.01: break
      ml, mr, mb, mt = ml + 1.1 * over[0], mr + 1.1 * over[1], mb + 1.1 * over[2], mt + 1.1 * over[3]
    for k, t in letters.items():
        x0, _, _, y1 = cell[k]; t.set_transform(fig.transFigure); t.set_position((x0 / W, y1 / H)); t.set_ha("left"); t.set_va("top"); t.set_visible(True)
def save(fig, name):
    finalize(fig)
    # Obesity guidelines: the figure number must appear on the image itself (required for PDF uploads); line art preferably 600 dpi.
    num = re.match(r"Figure(S?\d+)", name).group(1); bb = fig.get_tightbbox(fig.canvas.get_renderer()); w, h = fig.get_size_inches()
    fig.text(bb.x0 / w, bb.y1 / h + 0.1 / h, f"Figure {num}", transform=fig.transFigure, ha="left", va="bottom", fontsize=9, fontweight="bold", color=INK)  # top-left of the drawn content
    V = getattr(fig, "_vector", None)
    if V: V["raster"].set_visible(False); V["pdf_only"].set_visible(True)
    fig.savefig(os.path.join(F, f"{name}.pdf"), bbox_inches="tight", pad_inches=0.08, facecolor="white")
    if V:   # place the vector panel exactly over its image extent in the saved (tight) PDF
        import pypdf
        R = fig.canvas.get_renderer(); tb = fig.get_tightbbox(R); ext = V["raster"].get_window_extent(R); d = fig.dpi
        ox, oy = tb.x0 - 0.08, tb.y0 - 0.08   # page origin in inches (tight bbox minus pad)
        sx = (ext.width / d * 72) / V["size"][0]; tx, ty = (ext.x0 / d - ox) * 72, (ext.y0 / d - oy) * 72
        base = pypdf.PdfReader(os.path.join(F, f"{name}.pdf")); w = pypdf.PdfWriter(); w.add_page(base.pages[0]); ov = pypdf.PdfReader(V["pdf"]).pages[0]; mb = ov.mediabox
        w.pages[0].merge_transformed_page(ov, pypdf.Transformation().translate(-float(mb.left), -float(mb.bottom)).scale(sx, sx).translate(tx, ty)); w.write(os.path.join(F, f"{name}.pdf"))
        V["raster"].set_visible(True); V["pdf_only"].set_visible(False)
    fig.savefig(os.path.join(F, f"{name}.png"), dpi=600, bbox_inches="tight", pad_inches=0.08, facecolor="white")
    fig.savefig(os.path.join(F, f"{name}.tiff"), dpi=600, bbox_inches="tight", pad_inches=0.08, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
def src(name, df): df.to_csv(os.path.join(SD, name + ".csv"), index=False)
def rci(x, y):
    ok = ~(np.isnan(x) | np.isnan(y)); x, y = x[ok], y[ok]; n = len(x); r = np.corrcoef(x, y)[0, 1]; z = np.arctanh(r); se = 1 / np.sqrt(n - 3)
    return r, np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se), n
def r3(p):
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(repr(float(p))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
def _half_up(x, nd):   # round half up (Python float formatting would print 0.0305 as 0.030 and 0.0055 as 0.005)
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))
def ptxt(p): return "p < 0.001" if p < 0.001 else f"p {_half_up(p, 3)}" if p < 0.1 else f"p {_half_up(p, 2)}"
def vline(ax, x=0): ax.axvline(x, color=AXIS, lw=0.6, zorder=0)
def fitline(ax, x, y, color):
    ok = ~(np.isnan(x) | np.isnan(y)); b = np.polyfit(x[ok], y[ok], 1); xs = np.array([x[ok].min(), x[ok].max()]); ax.plot(xs, b[0] * xs + b[1], color=color, lw=1, alpha=0.7, zorder=1)

SC = pd.read_csv(os.path.join(FD, "program_scores_per_donor.csv")); MK = pd.read_csv(os.path.join(FD, "marker_scores_per_donor.csv")); MDM = pd.read_csv(os.path.join(OUT, "donor_metadata_masks.csv")).rename(columns={"DONOR ID": "donor"})
wsD = openpyxl.load_workbook(MANIFEST_XLSX, data_only=True)["Donors"]; rows = list(wsD.iter_rows(values_only=True)); MAN = pd.DataFrame(rows[1:], columns=rows[0]); MAN = MAN[MAN["Donor"].notna()].rename(columns={"Donor": "donor"})
yes = lambda c: MAN[c].astype(str).str.lower().str.startswith("yes")

# ============================================================ Figure 1
def figure1_panelA():
    """Panel A is the authors' Keynote schematic (data/figure_assets/Figure1A_keynote.pdf, Arial). The heart inside the Keynote export is a ~210-pixel crop of a larger
    picture with a logo underneath it, so the heart group (and with it the hidden logo) and the white slide background are removed from the page, and a higher-resolution heart
    (data/figure_assets/Figure1A_heart.webp) is drawn in the same place. Returns the cropped vector page (no heart), the heart image with white made transparent, the heart box within the crop (points,
    origin bottom left) and a raster composite of the whole panel for the PNG/TIFF outputs."""
    import pypdf, subprocess, tempfile, io
    from pypdf.generic import NameObject, StreamObject, RectangleObject
    INP = FIGURE_ASSETS; rd = pypdf.PdfReader(os.path.join(INP, "Figure1A_keynote.pdf")); pg = rd.pages[0]; c = pg.get_contents().get_data().decode("latin1")
    i = c.find("q 120.5585 613.0788 241.5928 300 re W"); j = c.find("/Im1 Do Q", i) + len("/Im1 Do Q"); assert i > 0 and j > i, "heart group not found in the Keynote page"
    seg = re.sub(r"\((?:\\.|[^\\)])*\)", "", c[i:j]); net = len(re.findall(r"(?<![\w/])q(?!\w)", seg)) - len(re.findall(r"(?<![\w/])Q(?!\w)", seg))
    c = c[:i] + "q " * net + c[j:]   # heart group and logo out; graphics-state nesting kept
    bg = "0.9999966 1 1 sc 0 1080 m 1920 1080 l 1920\n0 l 0 0 l h f"; assert c.count(bg) == 1, "slide background not found"; c = c.replace(bg, "")
    fo = pg["/Resources"]["/Font"]; logo = [k for k, v in fo.items() if "Helvetica" in str(v.get_object().get("/BaseFont"))]
    for k in logo: assert c.count(k + " ") == 0, "logo font still in use"; del fo[k]   # the logo's font (Helvetica-Bold) was used only by the removed logo
    HB = (120.5585, 613.0788, 120.5585 + 241.5928, 613.0788 + 300)   # the heart's clip box on the slide (PDF points, origin bottom left)
    w = pypdf.PdfWriter(); w.add_page(pg); st = StreamObject(); st.set_data(c.encode("latin1")); w.pages[0].replace_contents(st); buf = io.BytesIO(); w.write(buf)
    with tempfile.TemporaryDirectory() as td:   # crop to the drawn content plus the heart box
        fn = os.path.join(td, "a.pdf"); open(fn, "wb").write(buf.getvalue()); subprocess.run(["pdftoppm", "-r", "72", "-png", "-singlefile", fn, os.path.join(td, "a")], check=True)
        a = np.asarray(Image.open(os.path.join(td, "a.png")).convert("L")); ys, xs = np.nonzero(a < 250); Hp = a.shape[0]
    m = 4; x0 = min(xs.min(), HB[0]) - m; x1 = max(xs.max(), HB[2]) + m; y0 = min(Hp - ys.max(), HB[1]) - m; y1 = max(Hp - ys.min(), HB[3]) + m   # PDF points, origin bottom left
    w = pypdf.PdfWriter(); w.add_page(pypdf.PdfReader(io.BytesIO(buf.getvalue())).pages[0]); q = w.pages[0]; q.mediabox = RectangleObject([x0, y0, x1, y1]); q.cropbox = RectangleObject([x0, y0, x1, y1])
    vec = os.path.join(F, "Figure1A_vector_no_heart.pdf"); w.write(vec)   # intermediate: the schematic without the heart
    h = Image.open(os.path.join(INP, "Figure1A_heart.webp")).convert("RGB"); ha = np.asarray(h).astype(float); alpha = np.clip((765 - ha.sum(2)) / 30.0, 0, 1)   # near-white -> transparent
    heart = np.dstack([ha / 255, alpha])
    hw, hh = HB[2] - HB[0], HB[3] - HB[1]; s = min(hw / h.width, hh / h.height); bw, bh = h.width * s, h.height * s; cx, cy = (HB[0] + HB[2]) / 2, (HB[1] + HB[3]) / 2
    hbox = (cx - bw / 2 - x0, cx + bw / 2 - x0, cy - bh / 2 - y0, cy + bh / 2 - y0)   # heart extent within the crop (points)
    with tempfile.TemporaryDirectory() as td:   # raster composite at 1,200 dpi of the slide scale (about 600 dpi or more at print size)
        subprocess.run(["pdftoppm", "-r", "300", "-png", "-singlefile", vec, os.path.join(td, "v")], check=True); V = Image.open(os.path.join(td, "v.png")).convert("RGBA")
    k = V.width / (x1 - x0); comp = Image.new("RGBA", V.size, (255, 255, 255, 255)); H8 = Image.fromarray((heart * 255).astype(np.uint8)).resize((int(round(bw * k)), int(round(bh * k))), Image.LANCZOS)
    va = np.asarray(V).astype(float); va[..., 3] = np.clip((765 - va[..., :3].sum(2)) / 30.0, 0, 1) * 255; V = Image.fromarray(va.astype(np.uint8))   # page background -> transparent
    comp.alpha_composite(H8, (int(round(hbox[0] * k)), int(round(V.height - hbox[3] * k)))); comp.alpha_composite(V)   # vector drawn over the heart, as in Keynote (arrows start on the heart)
    return vec, (x1 - x0, y1 - y0), heart, hbox, np.asarray(comp.convert("RGB"))
def figure1():
    # panel A is the schematic across the full width; below it B over C on the left, D on the right
    vec, (pw, ph), heart, hbox, comp = figure1_panelA()
    fig = plt.figure(figsize=(7.2, 7.9)); gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 0.85, 0.75], width_ratios=[1.3, 1], hspace=0.35, wspace=0.35)
    ax = fig.add_subplot(gs[0, :]); ax.axis("off"); panel(ax, "A", x=0.0, y=1.0)
    imA = ax.imshow(comp, extent=(0, pw, 0, ph), interpolation="lanczos"); ax.set_xlim(0, pw); ax.set_ylim(0, ph)
    imH = ax.imshow(heart, extent=(hbox[0], hbox[1], hbox[2], hbox[3]), interpolation="lanczos", visible=False); ax.set_xlim(0, pw); ax.set_ylim(0, ph)
    fig._orig_frames = True
    fig._vector = dict(ax=ax, pdf=vec, size=(pw, ph), raster=imA, pdf_only=imH)   # save(): the PDF carries the Keynote page as vector over the heart image; PNG/TIFF carry the composite
    # B photographs with masks
    spec = importlib.util.spec_from_file_location("pc", os.path.join(HERE, "90_photo_coverage_check.py")); pc = importlib.util.module_from_spec(spec); spec.loader.exec_module(pc)
    pv = pd.read_csv(os.path.join(OUT, "coverage", "photo_check", "photo_vs_mask_coverage.csv")).set_index("donor"); cm = pd.read_csv(os.path.join(OUT, "coverage", "coverage_from_masks.csv")).set_index("donor"); d = "D06"; folder = pv.loc[d, "folder"]
    sub = gs[1, 0].subgridspec(1, 2, wspace=0.06)
    for j, (side, key, ck) in enumerate((("Anterior", "ant_photo", "ant_cov_sum"), ("Posterior", "pos_photo", "pos_cov_sum"))):
        a = fig.add_subplot(sub[0, j]); G, T = pc.side_masks(os.path.join(pc.B, folder), side); im = Image.open(os.path.join(pc.B, folder, pv.loc[d, key])); ori = im.getexif().get(274, 1); arr = np.asarray(im.convert("RGB"))[::4, ::4].copy(); G = G[::4, ::4]; T = T[::4, ::4]
        edge = lambda m, k: m & ~ndi.binary_erosion(m, iterations=k)
        arr[edge(G, 5)] = [255, 255, 255]; arr[edge(T, 4)] = [20, 20, 20]
        pim = Image.fromarray(arr); pim = pim.transpose({3: Image.ROTATE_180, 6: Image.ROTATE_270, 8: Image.ROTATE_90}[ori]) if ori in (3, 6, 8) else pim
        Gr = Image.fromarray(G); Gr = Gr.transpose({3: Image.ROTATE_180, 6: Image.ROTATE_270, 8: Image.ROTATE_90}[ori]) if ori in (3, 6, 8) else Gr; gy, gx = np.nonzero(np.asarray(Gr)); m = 40
        pim = pim.crop((max(gx.min() - m, 0), max(gy.min() - m, 0), min(gx.max() + m, pim.width), min(gy.max() + m, pim.height)))
        a.imshow(pim); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]; a.set_title(f"{side}\n{float(cm.loc[d, ck]):.0f} % covered", fontsize=6.5, fontweight="normal", color=INK2, pad=3)
        if j == 0: panel(a, "B", x=0.0, y=1.1); a.text(0.0, -0.05, "white line: ventricular outline\nblack lines: exposed myocardium", transform=a.transAxes, fontsize=5.8, color=INK2, va="top")
    # C donors per layer
    ax = fig.add_subplot(gs[2, 0]); panel(ax, "C", x=-1.25)
    L = [("RNA-seq, fat + myocardium", int(yes("USE: transcriptome (QC-pass pairs)").sum()), INK2), ("Targeted metabolomics, fat", int(yes("USE: targeted metabolomics EAT").sum()), EAT), ("Targeted metabolomics, myocardium", int(yes("USE: targeted metabolomics myocardium").sum()), MYO),
         ("Lipidomics, each tissue", int(yes("USE: lipidomics EAT").sum()), INK2), ("Untargeted metabolomics, each tissue", int(yes("USE: untargeted EAT").sum()), INK2), ("RNA-seq and metabolite layers", int(yes("In both RNA-seq and metabolomics sets").sum()), INK2)]
    for i, (lab, n, c) in enumerate(L[::-1]): ax.barh(i, n, height=0.55, color=c, alpha=0.85 if c != INK2 else 0.45); ax.text(n + 1, i, str(n), va="center", fontsize=6.8, color=INK)
    ax.set_yticks(range(len(L))); ax.set_yticklabels([l[0] for l in L[::-1]], fontsize=6.5); ax.set_xlim(0, 59); ax.set_xlabel("Donors"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    src("Figure1C", pd.DataFrame(L, columns=["layer", "donors", "colour"]).drop(columns="colour"))
    # D BMI vs coverage
    ax = fig.add_subplot(gs[1:, 1]); panel(ax, "D", x=-0.14); d = SC.dropna(subset=["coverage_anterior"]); r, lo, hi, n = rci(d.bmi.values, d.coverage_anterior.values)
    fitline(ax, d.bmi.values, d.coverage_anterior.values, MUTED); ax.scatter(d.bmi, d.coverage_anterior, s=22, color=INK2, alpha=0.75, edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xlabel("Body mass index (kg/m²)"); ax.set_ylabel("Anterior epicardial fat coverage (%)"); ax.set_title(f"r = {r:.2f} (95 % CI {lo:.2f} to {hi:.2f}), n = {n}", loc="left", fontsize=7, fontweight="normal", color=INK, pad=4)   # above the plot, clear of the points; ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    src("Figure1D", d[["donor", "bmi", "coverage_anterior"]]); fig._layout = dict(cols=[1.3, 1], rows=[1.25, 0.85, 0.75], panels=dict(A=(0, 1, 0, 2), B=(1, 2, 0, 1), C=(2, 3, 0, 1), D=(1, 3, 1, 2))); save(fig, "Figure1_design_and_exposures")

# ============================================================ Figure 2 (BMI)
def figure2():
    bp = pd.read_csv(os.path.join(OUT, "rna", "bmi_program_sample_permutation.csv")); bp = bp[bp.tissue == "EAT"]
    order = ["ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB"]
    sets = [("all 39", "o", "all 39 donors"), ("without D57", "s", "without D57 (BMI 48.8)"), ("without D57 and D10", "^", "without D57 and D10 (BMI > 41)")]
    fig = plt.figure(figsize=(7.2, 4.6)); gs = fig.add_gridspec(2, 3, width_ratios=[2.3, 0.45, 1.45], height_ratios=[1.35, 1], wspace=0.1, hspace=0.55); ax = fig.add_subplot(gs[:, 0]); vline(ax); panel(ax, "A", x=-0.5)
    for i, s in enumerate(order[::-1]):
        for k, (key, mk, lab) in enumerate(sets):
            r = bp[(bp.donors == key) & (bp.set == s)].iloc[0]; y = i + (1 - k) * 0.24; sig = r.mean_t_perm_p < 0.05; ax.plot(r.mean_t, y, marker=mk, ms=4.8, mfc=EAT if sig else "white", mec=EAT, mew=0.9, ls="none", zorder=3)
        r0 = bp[(bp.donors == "all 39") & (bp.set == s)].iloc[0]; ax.text(2.05, i, ptxt(r0.mean_t_perm_p), ha="right", va="center", fontsize=5.8, color=INK2)
    ax.axhline(4.5, color=AXIS, lw=0.5, ls=(0, (2, 2))); ax.set_xlim(-1.6, 2.1); ax.set_ylim(-0.6, len(order) - 0.4); ax.set_yticks(range(len(order))); ax.set_yticklabels([NAMES[s] for s in order[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("Set statistic for BMI, epicardial fat\n(mean t of the set − mean t of all genes)"); ax.text(2.05, len(order) - 0.45, "all 39", ha="right", va="bottom", fontsize=5.6, color=MUTED)
    ax.legend(handles=[Line2D([], [], marker=mk, ls="none", mfc="white", mec=EAT, ms=4.8, label=lab) for _, mk, lab in sets] + [Line2D([], [], marker="o", ls="none", mfc=EAT, mec=EAT, ms=4.8, label="filled: donor-permutation p < 0.05")], loc="lower left", bbox_to_anchor=(-0.45, 1.01), ncol=2, columnspacing=1.0, handletextpad=0.3)
    src("Figure2A", bp[bp.set.isin(order)][["donors", "n", "set", "n_genes", "mean_t", "mean_t_perm_p", "ES", "ES_perm_p"]])
    # B adipocyte marker score from the single-nucleus reference (script 99b); r is the age- and sex-adjusted value of the test table
    RM = pd.read_csv(os.path.join(OUT, "composition", "P8_EAT_reference_marker_scores.csv"), index_col=0); TT = pd.read_csv(os.path.join(OUT, "composition", "P8_reference_marker_score_tests.csv"))
    bm = MK.set_index("donor").bmi; d = pd.DataFrame({"donor": RM.index, "bmi": bm.reindex(RM.index).values, "adipocyte_score": RM.Adipocyte.values}); t = TT[(TT.group == "Adipocyte") & (TT.exposure == "BMI")].iloc[0]
    ax = fig.add_subplot(gs[0, 2]); fitline(ax, d.bmi.values, d.adipocyte_score.values, EAT); ax.scatter(d.bmi, d.adipocyte_score, s=16, color=EAT, alpha=0.8, edgecolor="white", linewidth=0.4, zorder=3)
    for dn, off, va in (("D57", (-4, -3), "top"), ("D10", (-3, 5), "baseline")): q = d[d.donor == dn].iloc[0]; ax.annotate(dn, (q.bmi, q.adipocyte_score), xytext=off, textcoords="offset points", fontsize=5.6, color=INK2, ha="right", va=va)   # D57 below its point, clear of the fit line
    ax.set_xlabel("BMI (kg/m²)"); ax.set_ylabel("Adipocyte marker score (z)"); ax.set_title("Adipocyte marker score, epicardial fat", loc="left", fontweight="normal", fontsize=7); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True); panel(ax, "B", x=-0.22)
    lo_, hi_ = d.adipocyte_score.min(), d.adipocyte_score.max(); ax.set_ylim(lo_ - 0.15, hi_ + 0.75); ax.text(0.97, 0.97, f"r = {t.r:+.2f} ({t.lo:+.2f} to {t.hi:+.2f})\n{ptxt(t.p)}, n = {int(t.n)}", transform=ax.transAxes, va="top", ha="right", fontsize=6.2, color=INK)
    src("Figure2B", d)
    # C program scores against BMI before and after adjustment for the adipocyte score (shared genes removed), from the 99b log
    rec = []
    for line in open(os.path.join(OUT, "composition", "99b_reference_marker_scores.log")):
        m = re.match(r"\s+(ADIPOGENESIS|FATTY_ACID_METABOLISM) score \((\d+) genes.*vs BMI: r ([-+]?[\d.]+) \(p ([\d.]+)\); adjusted for the Adipocyte score: r ([-+]?[\d.]+) \(p ([\d.]+)\)", line)
        if m: rec.append(dict(set=m.group(1), shared_genes_removed=int(m.group(2)), r_unadjusted=float(m.group(3)), p_unadjusted=float(m.group(4)), r_adjusted_for_adipocyte_score=float(m.group(5)), p_adjusted=float(m.group(6))))
    C = pd.DataFrame(rec); assert len(C) == 2
    ax = fig.add_subplot(gs[1, 2]); vline(ax)
    for i, r in enumerate(C.itertuples()):
        y = 1 - i; ax.plot([r.r_unadjusted, r.r_adjusted_for_adipocyte_score], [y, y], color=AXIS, lw=0.8, zorder=1)
        ax.plot(r.r_unadjusted, y, marker="o", ms=5, mfc=EAT if r.p_unadjusted < 0.05 else "white", mec=EAT, mew=0.9, ls="none", zorder=3); ax.plot(r.r_adjusted_for_adipocyte_score, y, marker="D", ms=4.4, mfc=EAT if r.p_adjusted < 0.05 else "white", mec=EAT, mew=0.9, ls="none", zorder=3)
        ax.text(-0.58, y + 0.22, NAMES[r.set], fontsize=6.4, color=INK2, va="bottom"); ax.text(0.28, y - 0.2, f"{ptxt(r.p_unadjusted)} → {ptxt(r.p_adjusted)}", fontsize=5.8, color=INK2, va="top", ha="right", bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"), zorder=4)
    ax.set_xlim(-0.6, 0.3); ax.set_ylim(-0.45, 1.75); ax.set_yticks([1, 0]); ax.set_yticklabels([]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("r with BMI, epicardial fat"); ax.set_title("Program score vs BMI, before and after adjustment", loc="left", fontweight="normal", fontsize=7); panel(ax, "C", x=-0.22)
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=EAT, ms=5, label="unadjusted"), Line2D([], [], marker="D", ls="none", mfc="white", mec=EAT, ms=4.4, label="adjusted for adipocyte score")], loc="upper left", bbox_to_anchor=(-0.02, -0.32), ncol=2, columnspacing=1.0, handletextpad=0.3)
    src("Figure2C", C); fig._layout = dict(cols=[1.45, 1], rows=[1.35, 1], panels=dict(A=(0, 2, 0, 1), B=(0, 1, 1, 2), C=(1, 2, 1, 2))); save(fig, "Figure2_BMI_and_gene_programs_in_epicardial_fat")

# ============================================================ Figure 4 (coverage; function figure3)
def figure3():
    cv = pd.read_csv(os.path.join(OUT, "coverage", "coverage_program_tests_masks.csv")); cv = cv[cv.exposure == "efc_ant"]; order = ["INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "FIBROSIS_curated", "ELECTRICAL_curated", "Macrophage_markers", "Tcell_markers", "Fibroblast_markers", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM"]
    fig = plt.figure(figsize=(7.2, 7.8)); gs = fig.add_gridspec(2, 40, height_ratios=[1.25, 1], hspace=0.42)
    lim = max(2.0, np.abs(cv.stat).max() * 1.15)
    for j, (tis, col) in enumerate((("EAT", EAT), ("myocardium", MYO))):
        ax = fig.add_subplot(gs[0, (10, 26)[j]:(24, 40)[j]]); vline(ax)   # two-column gap between the tissues
        for i, s in enumerate(order[::-1]):
            for adj, mk, dy in ((False, "o", 0.16), (True, "D", -0.16)):
                r = cv[(cv.tissue == tis) & (cv.set == s) & (cv.bmi_adjusted == adj)].iloc[0]; sig = r.perm_p < 0.05
                ax.plot(r.stat, i + dy, marker=mk, ms=4.6 if mk == "o" else 4.0, mfc=col if sig else "white", mec=col, mew=0.9, ls="none", zorder=3)
            r0 = cv[(cv.tissue == tis) & (cv.set == s) & (cv.bmi_adjusted == False)].iloc[0]; ax.text(lim * 0.98, i, ptxt(r0.perm_p), ha="right", va="center", fontsize=5.8, color=INK2)
        ax.set_ylim(-0.7, len(order) - 0.3); ax.set_xlim(-lim, lim); ax.set_xticks(np.arange(-np.floor(lim), np.floor(lim) + 1)); ax.set_yticks(range(len(order))); ax.set_yticklabels([NAMES[s] for s in order[::-1]] if j == 0 else []); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
        ax.set_title("Epicardial fat" if j == 0 else "Myocardium", loc="left"); ax.set_xlabel("Set statistic for anterior coverage"); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
        if j == 0: panel(ax, "A", x=-0.6)
        if j == 1: ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=INK2, ms=4.6, label="coverage"), Line2D([], [], marker="D", ls="none", mfc="white", mec=INK2, ms=4, label="coverage, adjusted for BMI"), Line2D([], [], marker="o", ls="none", mfc=INK2, mec=INK2, ms=4.6, label="filled: permutation p < 0.05 (none)")], loc="lower right", bbox_to_anchor=(1.0, 1.06), ncol=3, columnspacing=1.2, handletextpad=0.3)
    src("Figure4A", cv[["tissue", "bmi_adjusted", "n", "set", "n_genes", "stat", "perm_p", "genes_fdr10"]])
    # B score correlations
    sets = ["INFLAMMATORY_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "FIBROSIS_curated", "ELECTRICAL_curated", "EPITHELIAL_MESENCHYMAL_TRANSITION", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM"]; rec = []
    for j, (pre, col, lab) in enumerate((("EAT_", EAT, "Epicardial fat"), ("MYO_", MYO, "Myocardium"))):
        ax = fig.add_subplot(gs[1, (10, 17)[j]:(16, 23)[j]]); vline(ax)
        for i, s in enumerate(sets[::-1]):
            for expo, mk, dy, filled in (("coverage_anterior_resid", "o", 0.17, True), ("bmi_resid", "s", -0.17, False)):
                r, lo, hi, n = rci(SC[expo].values, SC[pre + s].values); ax.plot([lo, hi], [i + dy] * 2, color=col, lw=1.1, alpha=0.9 if filled else 0.55, solid_capstyle="round"); ax.plot(r, i + dy, marker=mk, ms=4.2, mfc=col if filled else "white", mec=col, mew=0.9, ls="none", zorder=3)
                rec.append(dict(tissue=lab, score=s, exposure="anterior coverage" if filled else "BMI", r=r, ci_low=lo, ci_high=hi, n=n))
        ax.set_xlim(-0.8, 0.8); ax.set_ylim(-0.6, len(sets) - 0.4); ax.set_yticks(range(len(sets))); ax.set_yticklabels([NAMES[s] for s in sets[::-1]] if j == 0 else []); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_title(lab, loc="left"); ax.set_xlabel("r (95 % CI)"); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
        if j == 0: panel(ax, "B", x=-1.6); ax.legend(handles=[Line2D([], [], marker="o", color=INK2, mfc=INK2, ms=4.2, lw=1.1, label="anterior coverage (n = 38)"), Line2D([], [], marker="s", color=INK2, mfc="white", ms=4.2, lw=1.1, alpha=0.7, label="BMI (n = 39)")], loc="upper center", bbox_to_anchor=(1.1, -0.2), ncol=2, columnspacing=1.2)
    src("Figure4B", pd.DataFrame(rec))
    # C scatter
    for j, (expo, xl) in enumerate((("coverage_anterior", "Anterior coverage (%)"), ("bmi", "BMI (kg/m²)"))):
        ax = fig.add_subplot(gs[1, (28, 35)[j]:(34, 40)[j] + (0, 1)[j]]); x = SC[expo].values; y = SC["EAT_INFLAMMATORY_RESPONSE"].values; rr, lo, hi, n = rci(SC[expo + "_resid"].values if expo == "coverage_anterior" else SC["bmi_resid"].values, y)
        fitline(ax, x, y, EAT); ax.scatter(x, y, s=16, color=EAT, alpha=0.8, edgecolor="white", linewidth=0.4, zorder=3); ax.set_xlabel(xl); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.set_title(f"r = {rr:+.2f}", loc="left", fontsize=6.8, fontweight="normal", color=INK)
        if j == 0: ax.set_ylabel("Inflammatory-response score, epicardial fat", fontsize=6.5); panel(ax, "C", x=-0.42)
        else: ax.set_yticklabels([])
    src("Figure4C", SC[["donor", "coverage_anterior", "bmi", "EAT_INFLAMMATORY_RESPONSE"]]); fig._layout = dict(cols=[1, 1], rows=[1.25, 1], panels=dict(A=(0, 1, 0, 2), B=(1, 2, 0, 1), C=(1, 2, 1, 2))); save(fig, "Figure4_coverage_and_gene_programs")

# ============================================================ Figure 3 (replication; function figure4)
def figure4():
    log = open(os.path.join(OUT, "replication", "82_combined_cohorts.log")).read(); blk = log.split("per-cohort standardised statistics")[1].split("combined tests")[0]; pc = {}
    for line in blk.splitlines()[1:]:
        m = re.match(r"\s+(.+?)\s{2,}([+-]\d+\.\d+)\s+([+-]\d+\.\d+)\s+([+-]\d+\.\d+)\s*$", line)
        if m: pc[m.group(1).strip()] = [float(m.group(i)) for i in (2, 3, 4)]
    cb = pd.read_csv(os.path.join(OUT, "replication", "combined_cohorts.csv")); progs = ["ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION"]
    coh = [("P8, 39 donors", "This study (n = 39)"), ("GSE263644 epicardial fat, BMI", "GSE263644 (n = 20)"), ("GSE179455 epicardial fat, obese vs lean", "GSE179455 (n = 14)"), ("GSE125856 epicardial fat, obese vs lean", "GSE125856 (n = 10)")]
    fig = plt.figure(figsize=(7.2, 5.4)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.95], hspace=0.6, wspace=0.18); rec = []
    for j, p in enumerate(progs):
        ax = fig.add_subplot(gs[0, j]); vline(ax); ax.axvline(-1.96, color=GRID, lw=0.6, ls=(0, (2, 2)), zorder=0); ax.axvline(1.96, color=GRID, lw=0.6, ls=(0, (2, 2)), zorder=0)
        for i, (key, lab) in enumerate(coh): z = pc[key][j]; ax.plot(z, len(coh) - i, marker="o", ms=5, mfc=EAT, mec="white", mew=0.6, ls="none", zorder=3); rec.append(dict(program=p, cohort=lab, z=z))
        r = cb[(cb.analysis == "PRIMARY: all four cohorts") & (cb.program == p)].iloc[0]; ax.plot(r.Z, 0, marker="D", ms=6.5, mfc=INK, mec="white", mew=0.6, ls="none", zorder=3); rec.append(dict(program=p, cohort="combined, four cohorts", z=r.Z, p_one_sided=r.p_one_sided, p_two_sided=r.p_two_sided))
        ax.axhline(0.5, color=AXIS, lw=0.5); ax.text(0.97, 0.03, f"combined p = {r.p_one_sided:.4f}" if r.p_one_sided < 0.01 else f"combined p = {r3(r.p_one_sided)}", transform=ax.transAxes, ha="right", fontsize=6.3, color=INK)
        ax.set_xlim(-3.6, 3.6); ax.set_ylim(-0.7, len(coh) + 0.5); ax.set_yticks(range(len(coh) + 1)); ax.set_yticklabels((["Combined (n = 83)"] + [c[1] for c in coh[::-1]]) if j == 0 else []); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.set_title(NAMES[p] + ("" if j < 2 else " (secondary)"), loc="left"); ax.set_xlabel("Standardised statistic (z)\n← lower with adiposity")
        if j == 0: panel(ax, "A", x=-0.72)
    src("Figure3A", pd.DataFrame(rec))
    # B sensitivity
    ana = [("PRIMARY: all four cohorts", "All four cohorts (primary)"), ("(a) without GSE125856", "Without GSE125856"), ("(b) external cohorts only (without P8)", "External cohorts only"), ("(b2) external without GSE125856", "External, without GSE125856"), ("(c) P8 without D57 and D10, all external", "This study without D57 and D10"), ("(d) all four, GSE179455 NovaSeq only", "GSE179455, one platform")]
    ax = fig.add_subplot(gs[1, :2]); vline(ax); ax.axvline(-1.96, color=GRID, lw=0.6, ls=(0, (2, 2)), zorder=0); panel(ax, "B", x=-0.36)
    for i, (key, lab) in enumerate(ana[::-1]):
        for k, (p, mk) in enumerate((("ADIPOGENESIS", "o"), ("FATTY_ACID_METABOLISM", "s"))):
            r = cb[(cb.analysis == key) & (cb.program == p)].iloc[0]; y = i + (0.17 if k == 0 else -0.17); sig = r.p_one_sided < 0.025; ax.plot(r.Z, y, marker=mk, ms=4.8, mfc=EAT if sig else "white", mec=EAT, mew=0.9, ls="none", zorder=3); ax.text(0.35 + k * 1.0, i, f"{r.p_one_sided:.4f}" if r.p_one_sided < 0.01 else f"{r.p_one_sided:.3f}", fontsize=5.8, color=INK2, va="center")
    ax.text(0.35, len(ana) + 0.05, "one-sided p", fontsize=5.4, color=MUTED, va="bottom"); ax.text(0.35, len(ana) - 0.42, "adipog.", fontsize=5.4, color=MUTED, va="bottom"); ax.text(1.35, len(ana) - 0.42, "fatty acid", fontsize=5.4, color=MUTED, va="bottom"); ax.set_xlim(-4, 2.3); ax.set_ylim(-0.6, len(ana) + 0.55); ax.set_yticks(range(len(ana))); ax.set_yticklabels([a[1] for a in ana[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True); ax.set_xlabel("Combined statistic (Z)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=EAT, ms=4.8, label="adipogenesis"), Line2D([], [], marker="s", ls="none", mfc="white", mec=EAT, ms=4.8, label="fatty-acid metabolism"), Line2D([], [], marker="o", ls="none", mfc=EAT, mec=EAT, ms=4.8, label="filled: p < 0.025")], loc="lower left", bbox_to_anchor=(-0.35, 1.0), ncol=3, columnspacing=1.0, handletextpad=0.3)
    src("Figure3B", cb)
    # C other depots (set statistic, mean t, so that every program result in the paper uses one statistic)
    cat = pd.read_csv(os.path.join(OUT, "replication", "replication_categorical_summary.csv")); l80 = open(os.path.join(OUT, "replication", "80_replication_GSE263644.log")).read().split("thymic adipose tissue")[1]
    thy = {p: float(re.search(p + r"\s+([+-]\d+\.\d+) \| ", l80).group(1)) for p in progs}
    bpm = pd.read_csv(os.path.join(OUT, "rna", "bmi_program_sample_permutation.csv")); bpm = bpm[(bpm.tissue == "EAT") & (bpm.donors == "all 39")].set_index("set"); thyp = {p: float(re.search(p + r"\s+[+-]\d+\.\d+ \| .*?\| p ([\d.]+)", l80).group(1)) for p in progs}
    def catd(c): return {p: (cat[(cat.cohort == c) & (cat.test == p)].observed.iloc[0], cat[(cat.cohort == c) & (cat.test == p)].p_two_sided.iloc[0]) for p in progs}
    dep = [("Epicardial, this study", {p: (bpm.loc[p, "mean_t"], bpm.loc[p, "mean_t_perm_p"]) for p in progs}), ("Thymic, GSE263644", {p: (thy[p], thyp[p]) for p in progs}), ("Mediastinal, GSE125856", catd("GSE125856 mediastinal fat, obese vs lean")), ("Subcutaneous, GSE125856", catd("GSE125856 subcutaneous fat, obese vs lean"))]
    ax = fig.add_subplot(gs[1, 2]); vline(ax); panel(ax, "C", x=-0.1); rec = []
    for i, (lab, d) in enumerate(dep[::-1]):
        col = EAT if i == len(dep) - 1 else MUTED
        for k, (p, mk) in enumerate(zip(progs, ("o", "s", "^"))): ax.plot(d[p][0], i + (1 - k) * 0.2, marker=mk, ms=4.6, mfc=col if d[p][1] < 0.05 else "white", mec=col, mew=0.9, ls="none", zorder=3); rec.append(dict(depot=lab, program=p, set_statistic=d[p][0], donor_permutation_p=d[p][1]))
    ax.set_xlim(-1.5, 0.6); ax.set_ylim(-0.6, len(dep) - 0.4); ax.set_yticks(range(len(dep))); ax.set_yticklabels([d[0] for d in dep[::-1]], fontsize=6.2); ax.yaxis.tick_right(); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True); ax.set_xlabel("Set statistic with adiposity\n(mean t of set − mean t of all genes)"); ax.set_title("Other fat depots", loc="left")
    ax.legend(handles=[Line2D([], [], marker=mk, ls="none", mfc="white", mec=MUTED, ms=4.8, label=NAMES[p].lower()) for p, mk in zip(progs, ("o", "s", "^"))] + [Line2D([], [], marker="o", ls="none", mfc=MUTED, mec=MUTED, ms=4.8, label="filled: donor-permutation p < 0.05")], loc="upper left", bbox_to_anchor=(-0.1, -0.32), ncol=1, handletextpad=0.3)
    src("Figure3C", pd.DataFrame(rec)); fig._layout = dict(cols=[1.7, 1], rows=[1, 0.95], panels=dict(A=(0, 1, 0, 2), B=(1, 2, 0, 1), C=(1, 2, 1, 2))); save(fig, "Figure3_replication_and_combined_test")

# ============================================================ Figure 5
def parse_targeted(path):
    out = {}
    for line in open(path):
        m = re.match(r"\s*(.+?)\s+n\s+(\d+) \| nominal\s+(\d+) of (\d+) \| FDR<0.1\s+(\d+),.*?perm p \(nominal count\) ([\d.]+)", line)
        if m: out.setdefault(m.group(1).strip(), dict(n=int(m.group(2)), nominal=int(m.group(3)), features=int(m.group(4)), fdr10=int(m.group(5)), perm_p=float(m.group(6))))
    return out
def figure5():
    t = parse_targeted(os.path.join(OUT, "targeted", "33c_targeted_efc_masks.log")); tb = pd.read_csv(os.path.join(OUT, "targeted", "targeted_BMI_summary.csv")); um = pd.read_csv(os.path.join(OUT, "untargeted", "untargeted_summary_masks.csv")); lp = pd.read_csv(os.path.join(OUT, "targeted", "lipid_coverage_masks_summary.csv"))
    ks = list(t); kprim = [k for k in ks if k.startswith("anterior coverage, deduplicated")]; tp = t[kprim[0]]; tbmi = t[[k for k in ks if k.startswith("BMI, median normalised")][0]]; tmyo = t[kprim[1]] if len(kprim) > 1 else None
    def U(tis, expo): r = um[um.analysis.str.startswith(f"{tis}: full table, " + ("QC-LOESS drift corrected + quantile normalised" if expo == "bmi" else "drift corrected + quantile normalised; anterior coverage"))].iloc[0]; return dict(nominal=int(r.nominal), features=int(r.features), fdr10=int(r.fdr10), perm_p=float(r.perm_p), n=int(r.n))
    def LP(key): r = lp[lp.analysis.str.startswith(key)].iloc[0]; return dict(nominal=int(r.nominal), features=int(r.species), fdr10=int(r.fdr10), perm_p=float(r.perm_p), n=int(r.n))
    rows = [("Targeted metabolome", tbmi, tp), ("Untargeted metabolome", U("EAT", "bmi"), U("EAT", "efc_ant")), ("Targeted lipidome", LP("EAT, BMI"), LP("EAT, anterior coverage (masks), cleaned"))]
    cb = pd.read_csv(os.path.join(OUT, "replication", "combined_cohorts.csv")); cvp = pd.read_csv(os.path.join(OUT, "coverage", "coverage_program_tests_masks.csv")); cvp = cvp[(cvp.tissue == "EAT") & (cvp.exposure == "efc_ant") & (cvp.bmi_adjusted == False)]
    fig = plt.figure(figsize=(7.2, 9.4)); gs = fig.add_gridspec(3, 20, height_ratios=[1.05, 1, 0.95], hspace=0.55)
    # A two exposures, two layers
    ax = fig.add_subplot(gs[0, :12]); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(-0.6, 9.6); panel(ax, "A", x=0.03, y=0.97)
    padi = cb[(cb.analysis == "PRIMARY: all four cohorts") & (cb.program == "ADIPOGENESIS")].p_one_sided.iloc[0]; pfa = cb[(cb.analysis == "PRIMARY: all four cohorts") & (cb.program == "FATTY_ACID_METABOLISM")].p_one_sided.iloc[0]
    cells = {(0, 0): (True, "Lower adipogenic\nand fatty-acid\nprograms", f"four cohorts combined:\np = {padi:.4f} and {pfa:.4f}"), (0, 1): (False, "No program, no gene", f"{len(cvp)} programs:\npermutation p {cvp.perm_p.min():.2f} to {cvp.perm_p.max():.2f}"),
             (1, 0): (False, "No association", f"features at p < 0.05:\ntargeted {tbmi['nominal']}/{tbmi['features']} (p {tbmi['perm_p']:.2f})\nuntargeted {rows[1][1]['nominal']:,}/{rows[1][1]['features']:,}\n(p {rows[1][1]['perm_p']:.2f})"), (1, 1): (True, "Exploratory;\nsample-wide (see E)", f"features at p < 0.05:\ntargeted {tp['nominal']}/{tp['features']} (p {tp['perm_p']:.3f})\nuntargeted {rows[1][2]['nominal']:,}/{rows[1][2]['features']:,}\n(p {rows[1][2]['perm_p']:.3f})")}
    X0, W, Y0, Hh = 1.9, 3.95, 0.3, 4.3
    for (i, j), (pos, head, sub) in cells.items():
        x = X0 + j * (W + 0.15); y = Y0 + (1 - i) * (Hh + 0.15); ax.add_patch(FancyBboxPatch((x, y), W, Hh, boxstyle="round,pad=0.0,rounding_size=0.15", fc="#e3eefb" if pos else "#f6f6f3", ec=EAT if pos else AXIS, lw=1.0 if pos else 0.6))
        ax.plot(x + 0.45, y + Hh - 0.6, marker="o", ms=6, mfc=EAT if pos else "white", mec=EAT if pos else MUTED, mew=1); ax.text(x + 0.85, y + Hh - 0.3, head, fontsize=6.6, fontweight="bold", color=INK, va="top", linespacing=1.15); ax.text(x + 0.25, y + 0.3, sub, fontsize=5.7, color=INK2, va="bottom", linespacing=1.35)
    for j, lab in enumerate(("BMI", "Anterior coverage")): ax.text(X0 + j * (W + 0.15) + W / 2, Y0 + 2 * Hh + 0.4, lab, ha="center", fontsize=7.5, fontweight="bold", color=INK)
    for i, lab in enumerate(("Gene\nprograms", "Metabolome")): ax.text(X0 - 0.2, Y0 + (1 - i) * (Hh + 0.15) + Hh / 2, lab, ha="right", va="center", fontsize=7.5, fontweight="bold", color=INK)
    ax.text(X0, -0.05, "Epicardial fat.\nLipidome: no association with either exposure (panel B).", fontsize=5.9, color=INK2, va="top")
    # B nominal counts as multiple of expected
    ax = fig.add_subplot(gs[0, 14:]); panel(ax, "B", x=-0.3); rec = []; ax.axhline(1, color=AXIS, lw=0.6, ls=(0, (2, 2)))
    for i, (lab, b, c) in enumerate(rows):
        for k, (d, expo) in enumerate(((b, "BMI"), (c, "anterior coverage"))):
            v = d["nominal"] / (0.05 * d["features"]); x = i + (k - 0.5) * 0.36; sig = d["perm_p"] < 0.05; ax.bar(x, v, width=0.32, color=EAT if k == 1 else "white", edgecolor=EAT, linewidth=0.9, hatch=None); ax.text(x, v + 0.12, ptxt(d["perm_p"]).replace("p ", ""), ha="center", fontsize=5.8, color=INK, fontweight="bold" if sig else "normal")
            rec.append(dict(layer=lab, exposure=expo, n=d["n"], nominal=d["nominal"], features=d["features"], ratio_to_expected=v, fdr10=d["fdr10"], perm_p=d["perm_p"]))
    ax.set_xticks(range(3)); ax.set_xticklabels(["Targeted\nmetabolites", "Untargeted\nfeatures", "Targeted\nlipids"], fontsize=7); ax.set_ylabel("Features at p < 0.05,\nmultiple of the number expected by chance"); ax.set_ylim(0, 7.6); ax.tick_params(axis="x", length=0); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.legend(handles=[Rectangle((0, 0), 1, 1, fc="white", ec=EAT, lw=0.9, label="BMI"), Rectangle((0, 0), 1, 1, fc=EAT, ec=EAT, label="anterior coverage")], loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.1, handleheight=0.8, columnspacing=1.0); ax.text(0.98, 0.97, "numbers: donor-permutation p", transform=ax.transAxes, fontsize=5.8, color=INK2, ha="right", va="top")
    src("FigureS7B", pd.DataFrame(rec))
    # C sensitivity of the targeted result
    var = [("Primary", tp["fdr10"]), ("Adjusted for BMI", t[[k for k in ks if "adjusted for BMI" in k][0]]["fdr10"]), ("Without D25\n(lowest coverage)", t[[k for k in ks if "without D25" in k][0]]["fdr10"]), ("Without donors\nbelow 60 %", t[[k for k in ks if "below 60" in k][0]]["fdr10"]), ("Not median-\nnormalised", t[[k for k in ks if k.startswith("same, unnormalised")][0]]["fdr10"]), ("Without structural\nheart disease", int(re.search(r"S4 EAT targeted metabolome, anterior coverage\s+n\s+\d+ \| nominal\s+\d+ of \d+ \| FDR<0.1\s+(\d+)", open(os.path.join(OUT, "sensitivity", "96_sensitivity_structural_disease.log")).read()).group(1)))]
    ax = fig.add_subplot(gs[1, 4:11]); panel(ax, "C", x=-0.75)
    for i, (lab, v) in enumerate(var[::-1]): ax.barh(i, v, height=0.6, color=EAT, alpha=1 if lab == "Primary" else 0.6); ax.text(v + 1.5, i, str(v), va="center", fontsize=6.5, color=INK)
    ax.set_yticks(range(len(var))); ax.set_yticklabels([v[0].replace("-\n", "-").replace("\n", " ") for v in var[::-1]], fontsize=6.3); ax.set_xlabel(f"Targeted metabolites at FDR < 0.1 (of {tp['features']}),\nanterior coverage, epicardial fat"); ax.set_xlim(0, 80); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    src("FigureS7C", pd.DataFrame(var, columns=["variant", "features_at_FDR_0.1"]).assign(variant=lambda d: d.variant.str.replace("-\n", "-").str.replace("\n", " ")))
    # D intensity caveat
    ui = pd.read_csv(os.path.join(FD, "untargeted_intensity_EAT.csv")).dropna(subset=["coverage_anterior"]); ax = fig.add_subplot(gs[1, 14:]); panel(ax, "D", x=-0.3); r, lo, hi, n = rci(ui.coverage_anterior.values, ui.mean_log2_intensity.values)
    fitline(ax, ui.coverage_anterior.values, ui.mean_log2_intensity.values, EAT); ax.scatter(ui.coverage_anterior, ui.mean_log2_intensity, s=16, color=EAT, alpha=0.8, edgecolor="white", linewidth=0.4, zorder=3); ax.set_xlabel("Anterior coverage (%)"); ax.set_ylabel("Mean log2 intensity per sample,\nuntargeted, epicardial fat"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_title(f"r = {r:+.2f}, n = {n}", loc="right", fontsize=6.8, fontweight="normal", color=INK); src("FigureS7D", ui)
    # E adjustment for sample-wide intensity and adipocyte content (script 68)
    mods = []
    for line in open(os.path.join(OUT, "annotation", "68_untargeted_composition_adjustment.log")):
        m = re.match(r"(M\S+) (.+?)\s+n (\d+) \| nominal\s+(\d+) of (\d+) \(perm p ([\d.]+)\) \| LPC/LPE set statistic ([-+][\d.]+) \(perm p ([\d.]+)\) \| confirmed LPC/LPE partial r ([-+][\d.]+)", line)
        if m: mods.append(dict(model=m.group(1), description=m.group(2).strip(), n=int(m.group(3)), nominal=int(m.group(4)), features=int(m.group(5)), perm_p=float(m.group(6)), lpc_set=float(m.group(7)), lpc_set_p=float(m.group(8)), lpc_confirmed_partial_r=float(m.group(9))))
    E5 = pd.DataFrame(mods); assert len(E5) == 5, len(E5)
    # M0 is the primary run's "drift corrected, not quantile normalised" analysis (script 41c): show that run's permutation p, so the same analysis
    # carries the same numbers everywhere (script 68's own draw gave 0.010 against 41c's 0.014; same count, 1,048)
    u41 = pd.read_csv(os.path.join(OUT, "untargeted", "untargeted_summary_masks.csv")).set_index("analysis").loc["EAT: drift corrected, not quantile normalised; anterior coverage"]
    m0 = E5.model == "M0"; assert int(E5.loc[m0, "nominal"].iloc[0]) == int(u41.nominal); E5.loc[m0, "perm_p"] = float(u41.perm_p)
    labs = {"M0": "Age, sex\n(n 44)", "M1": "+ total\nintensity\n(n 44)", "M0'": "Age, sex\n(n 33)", "M2": "+ adipocyte\nscore (n 33)", "M3": "+ both\n(n 33)"}
    ax = fig.add_subplot(gs[2, 0:9]); panel(ax, "E", x=-0.22); ax.axhline(1, color=AXIS, lw=0.6, ls=(0, (2, 2)))
    for i, r in E5.iterrows():
        v = r.nominal / (0.05 * r.features); adj = r.model in ("M1", "M2", "M3"); ax.bar(i, v, width=0.62, color=EAT if adj else "white", edgecolor=EAT, linewidth=0.9)
        ax.text(i, v + 0.1, ptxt(r.perm_p).replace("p ", ""), ha="center", fontsize=5.8, color=INK, fontweight="bold" if r.perm_p < 0.05 else "normal")
    ax.set_xticks(range(5)); ax.set_xticklabels([labs[m] for m in E5.model], fontsize=5.6); ax.tick_params(axis="x", length=0); ax.set_ylim(0, 5.5); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_ylabel("Untargeted features at p < 0.05\nwith coverage, multiple of chance", fontsize=6.3); ax.set_title("Quantile normalisation off; numbers: permutation p", loc="left", fontweight="normal", fontsize=6.3)
    ax = fig.add_subplot(gs[2, 12:20]); panel(ax, "F", x=-0.08); ax.axvline(0, color=AXIS, lw=0.6)
    for i, r in E5.iloc[::-1].reset_index(drop=True).iterrows():
        adj = r.model in ("M1", "M2", "M3"); ax.plot(r.lpc_confirmed_partial_r, i, marker="o", ms=5.5, mfc=EAT if adj else "white", mec=EAT, mew=0.9, ls="none")
        ax.text(0.03, i, f"set {r.lpc_set:+.2f}, p {r.lpc_set_p:.3f}", va="center", fontsize=5.6, color=INK2)
    ax.set_yticks(range(5)); ax.set_yticklabels([labs[m].replace("\n", " ") for m in E5.model[::-1]], fontsize=5.8); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.set_xlim(-0.7, 0.45); ax.set_xlabel("Partial r, 14 MSE-confirmed LPC/LPE\nfeatures with coverage", fontsize=6.3); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_title("Lysophospholipids", loc="left", fontweight="normal", fontsize=6.3)
    src("FigureS7EF", E5); fig._layout = dict(cols=[1.15, 1], rows=[1.05, 1, 0.95], panels=dict(A=(0, 1, 0, 1), B=(0, 1, 1, 2), C=(1, 2, 0, 1), D=(1, 2, 1, 2), E=(2, 3, 0, 1), F=(2, 3, 1, 2))); save(fig, "FigureS7_two_exposures_two_layers")

# ============================================================ Figure 6
def figure6():
    cp = pd.read_csv(os.path.join(FD, "coupling_EAT_inflammatory.csv")); fig = plt.figure(figsize=(7.2, 3.3)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.55], wspace=0.75)
    ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", x=-0.2); x = SC.EAT_INFLAMMATORY_RESPONSE.values; y = SC.MYO_INFLAMMATORY_RESPONSE.values; r, lo, hi, n = rci(x, y); fitline(ax, x, y, INK2)
    ax.scatter(x, y, s=20, color=INK2, alpha=0.8, edgecolor="white", linewidth=0.5, zorder=3); ax.set_xlabel("Inflammatory-response score, epicardial fat"); ax.set_ylabel("Inflammatory-response score, myocardium"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.text(0.04, 0.96, f"r = {r:.2f} (95 % CI {lo:.2f} to {hi:.2f})\nn = {n} donors", transform=ax.transAxes, va="top", fontsize=6.8, color=INK); src("Figure5A", SC[["donor", "EAT_INFLAMMATORY_RESPONSE", "MYO_INFLAMMATORY_RESPONSE"]])
    ax = fig.add_subplot(gs[0, 1]); vline(ax); panel(ax, "B", x=-0.5)
    for i, (_, q) in enumerate(cp.iloc[::-1].iterrows()):
        ax.add_patch(Rectangle((q.null_lo, i - 0.36), q.null_hi - q.null_lo, 0.72, fc="#ecebe6", ec="none", zorder=0))
        ax.plot([q.lo, q.hi], [i + 0.15] * 2, color=MYO, lw=1.2, solid_capstyle="round"); ax.plot(q.r, i + 0.15, marker="o", ms=4.8, mfc=MYO, mec=MYO, ls="none", zorder=3)
        ax.plot([q.adj_lo, q.adj_hi], [i - 0.15] * 2, color=MYO, lw=1.0, alpha=0.6, solid_capstyle="round"); ax.plot(q.r_adjusted, i - 0.15, marker="o", ms=4.8, mfc="white", mec=MYO, mew=0.9, ls="none", zorder=3)
    ax.set_xlim(-0.85, 0.9); ax.set_ylim(-0.6, len(cp) - 0.4); ax.set_yticks(range(len(cp))); ax.set_yticklabels([NAMES[s] for s in cp.myocardial_score[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("Correlation with the inflammatory-response score\nof epicardial fat, r (95 % CI)"); ax.set_title("Myocardial score", loc="left")
    ax.legend(handles=[Line2D([], [], marker="o", color=MYO, mfc=MYO, ms=4.8, lw=1.2, label="age and sex removed"), Line2D([], [], marker="o", color=MYO, mfc="white", ms=4.8, lw=1.0, alpha=0.8, label="plus eight covariates"), Rectangle((0, 0), 1, 1, fc="#ecebe6", ec="none", label="95 % range, random myocardial gene sets")], loc="lower right", bbox_to_anchor=(1.0, 1.08), ncol=2, columnspacing=1.0, handletextpad=0.4)
    src("Figure5B", cp); fig._layout = dict(cols=[1, 1.55], rows=[1], panels=dict(A=(0, 1, 0, 1), B=(0, 1, 1, 2))); save(fig, "Figure5_coupling_between_tissues")

# ============================================================ Table 1
def table1():
    """Table 1: race groups with one donor merged into Other (as in the donor file, script 70b) and a not-recorded row; cause of death
    'not recorded' kept with the other causes and DCD spelled out; footnotes. Writes figures/Table1.csv, Table1.md and Table1.docx (editable table for the journal)."""
    M = MAN.merge(MDM[["donor", "efc_ant", "efc_post"]], on="donor", how="left"); sets = [("Transcriptome", yes("USE: transcriptome (QC-pass pairs)").values), ("Metabolite layers", yes("USE: targeted metabolomics EAT").values)]; rows = []
    def ms(v): v = pd.to_numeric(v, errors="coerce").dropna(); return f"{v.mean():.1f} ± {v.std(ddof=1):.1f} ({v.min():.1f}–{v.max():.1f})"
    def mi(v): v = pd.to_numeric(v, errors="coerce").dropna(); return f"{v.median():.1f} ({v.quantile(.25):.1f}–{v.quantile(.75):.1f}); n = {len(v)}"
    def cnt(v, val): v = v.astype(str).str.lower(); k = (v == "yes").sum() if val == "yes" else (v == val).sum(); N = (v.isin(["yes", "no"])).sum(); return f"{k} / {N} ({100 * k / N:.0f} %)"
    def add(label, fn, note=""): rows.append([label, note] + [fn(M[m]) for _, m in sets])
    def blank(v): return v.isna() | v.astype(str).str.strip().isin(["", "None", "nan"])
    LISTED = ["White", "Black", "Asian", "Hispanic"]
    add("Donors, n", lambda d: str(len(d))); add("Age, years: mean ± SD (range)", lambda d: ms(d["Age"])); add("Female sex, n (%)", lambda d: f"{(d['Sex'] == 'Female').sum()} ({100 * (d['Sex'] == 'Female').mean():.0f} %)")
    for race in LISTED: add(f"Race or ethnicity: {race}, n", lambda d, race=race: str((d["Race"] == race).sum()), "a" if race == "White" else "")
    add("Race or ethnicity: Other, n", lambda d: str((~blank(d["Race"]) & ~d["Race"].isin(LISTED)).sum())); add("Race or ethnicity: not recorded, n", lambda d: str(blank(d["Race"]).sum()))
    add("BMI, kg/m²: mean ± SD (range)", lambda d: ms(d["BMI"]))
    for lab, key in (("under 18.5", "underweight"), ("18.5–24.9", "normal"), ("25–29.9", "overweight"), ("30 or above", "obese")): add(f"BMI {lab}, n", lambda d, key=key: str(d["BMI class"].astype(str).str.startswith(key).sum()))
    add("Anterior coverage, %: median (IQR)", lambda d: mi(d["efc_ant"]), "b"); add("Posterior coverage, %: median (IQR)", lambda d: mi(d["efc_post"]), "b")
    for lab, col in (("Hypertension", "Hypertension"), ("Coronary artery disease", "CAD (coded)"), ("Diabetes", "Diabetes"), ("Smoking", "Smoker")): add(f"{lab}, n / known (%)", lambda d, col=col: cnt(d[col], "yes"), "c" if lab == "Hypertension" else "")
    for cod, lab in (("Brain Death", "brain death"), ("Head Trauma", "head trauma"), ("Stroke", "stroke"), ("Anoxia", "anoxia"), ("DCD", "donation after circulatory death (DCD)")): add(f"Cause of death: {lab}, n", lambda d, cod=cod: str((d["Cause of death"] == cod).sum()), "d" if cod == "Brain Death" else "")
    add("Cause of death: not recorded, n", lambda d: str(blank(d["Cause of death"]).sum()))
    CH = pd.read_csv(os.path.join(OUT, "cardiac_history.csv")); M2 = M.merge(CH[["donor", "heart_disease_original", "lvef", "structural_disease"]], on="donor", how="left"); hd = M2["heart_disease_original"].fillna("").str.lower()
    pats = [("Myocardial infarction or ischaemic disease", r"\bmi\b|infarct|ischemic"), ("Atrial fibrillation or flutter", r"afib|\baf\b|flutter"), ("Sinus tachycardia", r"tac"), ("Left ventricular hypertrophy", r"lvh"), ("Heart failure or cardiomyopathy", r"chf|cardiomyopathy"), ("Valve disease", r"regurg|stenosis|valve")]
    for k, (lab, pat) in enumerate(pats): rows.append([f"Cardiac history: {lab.lower()}, n", "e" if k == 0 else ""] + [str(int(hd[m].str.contains(pat, regex=True).sum())) for _, m in sets])
    rows.append(["Cardiac history: normal or none recorded, n", ""] + [str(int((hd[m].str.strip().isin(["normal", "none", ""]) | hd[m].str.startswith("normal")).sum())) for _, m in sets])
    def ef(v): v = pd.to_numeric(v, errors="coerce").dropna(); return f"{v.median():.2f} ({v.min():.2f}–{v.max():.2f}); n = {len(v)}; below 0.40: {(v < 0.40).sum()}"
    rows.append(["LV ejection fraction: median (range); n recorded", ""] + [ef(M2["lvef"][m]) for _, m in sets])
    rows.append(["Structural heart disease (infarction, heart failure or ejection fraction below 0.40), n", "f"] + [str(int((M2["structural_disease"][m] == "yes").sum())) for _, m in sets])
    T = pd.DataFrame(rows, columns=["Characteristic", "note"] + [f"{n} set" for n, _ in sets])
    for c in T.columns[2:]:   # every grouped block must account for every donor
        n = int(T.loc[0, c])
        for pre in ("Race or ethnicity", "Cause of death", "BMI under|BMI 18|BMI 25|BMI 30"): assert T[T.Characteristic.str.contains("^(?:" + pre + ")")][c].astype(int).sum() == n, (pre, c)
    TITLE = "Table 1. Donor characteristics"
    NOTES = ["Abbreviations: BMI, body mass index; DCD, donation after circulatory death; IQR, interquartile range; LV, left ventricular; SD, standard deviation.",
             ("a", "As recorded in the donor history, where race and Hispanic ethnicity share one field; a group with a single donor is shown as Other."),
             ("b", "Percentage of the ventricular surface below the atrioventricular groove covered by epicardial fat, from masks drawn on the heart photographs; donors with a usable photograph."),
             ("c", "Applies to the four comorbidity rows: donors with the condition / donors for whom the item was recorded."),
             ("d", "Categories as recorded in the donor history."), ("e", "A donor can appear in more than one cardiac history row."),
             ("f", "These donors were removed in the structural-disease sensitivity analyses.")]
    sup = dict(zip("abcdef", "ᵃᵇᶜᵈᵉᶠ")); lab = [r.Characteristic + (" " + sup[r.note] if r.note else "") for r in T.itertuples()]
    out = T.drop(columns="note").assign(Characteristic=lab); out.to_csv(os.path.join(F, "Table1.csv"), index=False)
    with open(os.path.join(F, "Table1.md"), "w") as fh:
        fh.write(f"**{TITLE}**\n\n| " + " | ".join(out.columns) + " |\n|" + "---|" * len(out.columns) + "\n")
        for r in out.values: fh.write("| " + " | ".join(r) + " |\n")
        fh.write("\n" + "\n".join((n if isinstance(n, str) else f"{sup[n[0]]} {n[1]}") + "  " for n in NOTES) + "\n")
    # Word version: three horizontal rules (above and below the header, below the last row), Times New Roman 10 pt, footnote letters as superscript
    from docx import Document; from docx.shared import Pt, Inches; from docx.oxml import OxmlElement; from docx.oxml.ns import qn; from docx.enum.text import WD_ALIGN_PARAGRAPH
    doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(10); st.paragraph_format.space_after = Pt(0)
    sec = doc.sections[0]; sec.left_margin = sec.right_margin = Inches(1); sec.top_margin = sec.bottom_margin = Inches(0.6)   # one page
    p = doc.add_paragraph(); p.add_run(TITLE).bold = True; p.paragraph_format.space_after = Pt(6)
    tb = doc.add_table(rows=1 + len(T), cols=3); tb.autofit = False
    def rule(cell, edge):
        tcPr = cell._tc.get_or_add_tcPr(); b = tcPr.find(qn("w:tcBorders"))
        if b is None: b = OxmlElement("w:tcBorders"); tcPr.append(b)
        e = OxmlElement(f"w:{edge}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "6"); e.set(qn("w:color"), "000000"); b.append(e)
    heads = ["Characteristic", f"Transcriptome set\n(n = {T.iloc[0, 2]})", f"Metabolite layers set\n(n = {T.iloc[0, 3]})"]
    for j, h in enumerate(heads): c = tb.rows[0].cells[j]; c.paragraphs[0].add_run(h).bold = True; c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER if j else None; rule(c, "top"); rule(c, "bottom")
    for i, r in enumerate(T.itertuples(index=False), 1):
        c = tb.rows[i].cells; c[0].paragraphs[0].add_run(r[0])
        if r[1]: x = c[0].paragraphs[0].add_run(r[1]); x.font.superscript = True
        for j in (1, 2): c[j].paragraphs[0].add_run(str(r[j + 1])); c[j].paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
    for c in tb.rows[-1].cells: rule(c, "bottom")
    W3 = (2.9, 1.8, 1.8); tblPr = tb._tbl.tblPr; lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed"); tblPr.append(lay)   # fixed column widths (Word and LibreOffice)
    for gc, w in zip(tb._tbl.tblGrid.findall(qn("w:gridCol")), W3): gc.set(qn("w:w"), str(int(w * 1440)))
    for j, w in enumerate(W3):
        for row in tb.rows: row.cells[j].width = Inches(w)
    for n in NOTES:
        q = doc.add_paragraph(); q.paragraph_format.space_before = Pt(1)
        if isinstance(n, str): rr = q.add_run(n); rr.font.size = Pt(9)
        else: a = q.add_run(n[0]); a.font.superscript = True; a.font.size = Pt(9); b_ = q.add_run(" " + n[1]); b_.font.size = Pt(9)
    doc.save(os.path.join(F, "Table1.docx"))
    print(out.to_string(index=False))

if __name__ == "__main__":
    import sys; which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "T"]
    for k, fn in (("1", figure1), ("2", figure2), ("3", figure3), ("4", figure4), ("5", figure5), ("6", figure6), ("T", table1)):
        if k in which: fn(); print("done", k)
