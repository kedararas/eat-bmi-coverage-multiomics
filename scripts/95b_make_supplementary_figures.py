"""Supplementary figures S1 to S6, S8 and S9 (Figure S7, the metabolome figure, is made by 95_make_figures.py).
Every number is read from the analysis outputs (out/, out/figures/data/; the figures/data/ files for S6C and S5C-D are written by 94b_export_supplementary_figure_data.R);
nothing is typed in by hand. Style, colours and helpers are those of 95_make_figures.py (blue = epicardial fat, orange = myocardium; filled marker = p < 0.05).
Outputs:
  out/figures/FigureS1..S9 except S7 (.pdf; .png and .tiff at 600 dpi; figure number printed on the image, as for the main figures);
  out/figures/panels/FigureS#/FigureS#<panel>.pdf and .png (600 dpi), one file per panel without letter or figure number, for assembling the figures by hand;
  out/figures/source_data/FigureS#<panel>.csv.
Usage: python3 95b_make_supplementary_figures.py [S1 S2 ...]   (default: all)
"""
import os, re, sys, importlib.util, numpy as np, pandas as pd
from scipy.stats import fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("f95", os.path.join(HERE, "95_make_figures.py")); f95 = importlib.util.module_from_spec(spec); spec.loader.exec_module(f95)
plt, Line2D, Image = f95.plt, f95.Line2D, f95.Image
EAT, MYO, INK, INK2, MUTED, GRID, AXIS = f95.EAT, f95.MYO, f95.INK, f95.INK2, f95.MUTED, f95.GRID, f95.AXIS
OUT, F, FD, NAMES, ptxt, src, vline, fitline, rci = f95.OUT, f95.F, f95.FD, dict(f95.NAMES), f95.ptxt, f95.src, f95.vline, f95.fitline, f95.rci
NAMES.update({"Fibroblast_markers": "Fibroblast markers", "COMPLEMENT": "Complement"})
DIV = plt.get_cmap("PRGn")            # diverging colour for signed statistics (blue and orange are reserved for the two tissues)
PAN = os.path.join(F, "panels")

def tidy(ax, grid_axis="x"):
    if grid_axis: ax.grid(axis=grid_axis, color=GRID, lw=0.4); ax.set_axisbelow(True)
def label_clear(ax, text, xy, pts, fs=5.6, placed=None):
    """Point label placed at the nearest offset whose text box covers no plotted point and no earlier label (no label sits on data);
    labels set further out get a thin leader line to their point."""
    fig = ax.figure; R = fig.canvas.get_renderer(); P = ax.transData.transform(pts)
    cands = []
    for dist in (4, 9, 14):
        for dx, dy in ((0, 1), (1, 0), (-1, 0), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)):
            ha = "center" if dx == 0 else ("left" if dx > 0 else "right"); va = "center" if dy == 0 else ("bottom" if dy > 0 else "top")
            cands.append(((dx * dist, dy * dist), ha, va, dist > 4))
    for off, ha, va, lead in cands:
        kw = dict(arrowprops=dict(arrowstyle="-", lw=0.4, color=INK2, shrinkA=0, shrinkB=2)) if lead else {}
        a = ax.annotate(text, xy, xytext=off, textcoords="offset points", ha=ha, va=va, fontsize=fs, color=INK, **kw); bb = a.get_window_extent(R)
        hit = ((P[:, 0] + 2 > bb.x0) & (P[:, 0] - 2 < bb.x1) & (P[:, 1] + 2 > bb.y0) & (P[:, 1] - 2 < bb.y1)).any()
        hit = hit or any(bb.x1 > q.x0 - 1 and bb.x0 < q.x1 + 1 and bb.y1 > q.y0 - 1 and bb.y0 < q.y1 + 1 for q in (placed or []))
        if not hit:
            if placed is not None: placed.append(bb)
            return a
        a.remove()
    return ax.annotate(text, xy, xytext=(0, 4), textcoords="offset points", ha="center", va="bottom", fontsize=fs, color=INK)
def build(name, size, gskw, panels):
    """panels: list of (letter, slot(gs) -> SubplotSpec, draw(fig, spec) -> axis for the letter, standalone size, letter x offset)."""
    fig = plt.figure(figsize=size); gs = fig.add_gridspec(**gskw)
    groups, cells = {}, {}
    for letter, slot, draw, _, lx in panels:
        before = list(fig.axes); sp = slot(gs); f95.panel(draw(fig, sp), letter, x=lx); groups[letter] = [a for a in fig.axes if a not in before]
        r, c = sp.rowspan, sp.colspan; cells[letter] = (r.start, r.stop, c.start, c.stop)
    fig._layout = dict(cols=gskw.get("width_ratios", [1] * gskw.get("ncols", 1)), rows=gskw.get("height_ratios", [1] * gskw.get("nrows", 1)), panels=cells, groups=groups)   # aligned panel grid (95.arrange)
    f95.save(fig, name)
    num = re.match(r"Figure(S\d+)", name).group(1); d = os.path.join(PAN, f"Figure{num}"); os.makedirs(d, exist_ok=True)
    for letter, _, draw, psize, _ in panels:
        pf = plt.figure(figsize=psize)
        try: draw(pf, pf.add_gridspec(1, 1)[0], strip=False)
        except TypeError: draw(pf, pf.add_gridspec(1, 1)[0])
        f95.finalize(pf, max_w=None)   # single panels: same 7 pt minimum; final size is set when assembling
        for ext, kw in (("pdf", {}), ("png", {"dpi": 600})): pf.savefig(os.path.join(d, f"Figure{num}{letter}.{ext}"), bbox_inches="tight", pad_inches=0.05, facecolor="white", **kw)
        plt.close(pf)

# ============================================================ Figure S1. RNA-seq quality control
def figureS1():
    Q = pd.read_csv(os.path.join(OUT, "rna_library_qc.csv")); Q["tissue"] = Q["sample"].str[-1]; Q["donor"] = Q["sample"].str[:-1]
    Q["read_pairs_M"] = Q.input_read_pairs / 1e6; Q["reverse_pct"] = 100 * Q.frac_rev
    print(f"S1: libraries {len(Q)}; median read pairs {Q.read_pairs_M.median():.1f} M (range {Q.read_pairs_M.min():.1f} to {Q.read_pairs_M.max():.1f}); unique mapping median {Q.uniq_pct.median():.1f} %")
    src("FigureS1ABC", Q[["sample", "tissue", "read_pairs_M", "uniq_pct", "reverse_pct"]])
    rng = np.random.default_rng(1)
    jit = {s: rng.uniform(-0.17, 0.17) for s in Q["sample"]}
    def strip(col, ylab, title):
        def draw(fig, sp):
            ax = fig.add_subplot(sp)
            for i, (t, c) in enumerate((("A", EAT), ("M", MYO))):
                q = Q[Q.tissue == t]; bad = q["sample"] == "D55M"
                ax.scatter([i + jit[s] for s in q["sample"][~bad]], q[col][~bad], s=10, color=c, alpha=0.8, edgecolor="white", linewidth=0.3, zorder=3)
                ax.plot([i - 0.28, i + 0.28], [q[col].median()] * 2, color=INK, lw=0.9, zorder=4)
                if bad.any(): v = q[col][bad].iloc[0]; ax.scatter([i], [v], s=22, marker="x", color=INK, lw=1, zorder=5); ax.annotate("D55M", (i, v), xytext=(6, 0), textcoords="offset points", fontsize=5.8, color=INK, va="center")
            ax.set_xticks([0, 1]); ax.set_xticklabels(["Epicardial\nfat", "Myocardium"]); ax.set_xlim(-0.6, 1.6); ax.set_ylabel(ylab); tidy(ax, "y")
            ax.set_title(title, loc="left", fontweight="normal", fontsize=7); return ax
        return draw
    # D sex concordance from XIST and Y-chromosome genes
    cnt = pd.read_csv(os.path.join(OUT, "rna_counts_folded_60623.csv.gz"), index_col=0); md = pd.read_csv(os.path.join(OUT, "donor_metadata.csv"), index_col=0)
    cpm = cnt / cnt.sum() * 1e6; L = np.log2(cpm + 1)
    Y = {"RPS4Y1": "ENSG00000129824", "DDX3Y": "ENSG00000067048", "UTY": "ENSG00000183878", "KDM5D": "ENSG00000012817", "EIF1AY": "ENSG00000198692", "USP9Y": "ENSG00000114374", "ZFY": "ENSG00000067646"}
    S = pd.DataFrame({"library": L.columns, "XIST": L.loc["ENSG00000229807"].values, "Y_genes": L.loc[list(Y.values())].mean().values})
    S["tissue"] = S.library.str[-1]; S["recorded_sex"] = md.reindex(S.library.str[:-1])["sex"].values; S["expression_sex"] = np.where(S.XIST > S.Y_genes, "Female", "Male")
    agree = int((S.recorded_sex == S.expression_sex).sum()); print(f"S1D: sex concordance {agree} of {len(S)}"); src("FigureS1D", S)
    def drawD(fig, sp):
        ax = fig.add_subplot(sp)
        for t, c in (("A", EAT), ("M", MYO)):
            for sx, mk in (("Female", "o"), ("Male", "^")):
                q = S[(S.tissue == t) & (S.recorded_sex == sx)]; ax.scatter(q.Y_genes, q.XIST, s=12, marker=mk, color=c, alpha=0.8, edgecolor="white", linewidth=0.3, zorder=3)
        ax.set_xlabel("Y-chromosome genes, mean log2(CPM + 1)\n(" + ", ".join(Y) + ")"); ax.set_ylabel("XIST, log2(CPM + 1)"); tidy(ax, None); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.set_title(f"Sex from expression agrees with the record: {agree} of {len(S)} libraries", loc="left", fontweight="normal", fontsize=7)
        ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=MUTED, ms=4, label="recorded female"), Line2D([], [], marker="^", ls="none", color=MUTED, ms=4, label="recorded male"),
                           Line2D([], [], marker="s", ls="none", color=EAT, ms=4, label="epicardial fat"), Line2D([], [], marker="s", ls="none", color=MYO, ms=4, label="myocardium")], loc="center right", fontsize=6)
        return ax
    build("FigureS1_RNAseq_quality_control", (7.2, 5.2), dict(nrows=2, ncols=3, height_ratios=[1, 1.15], hspace=0.55, wspace=0.55),  # D spans two columns; the third is left for the legend
          [("A", lambda g: g[0, 0], strip("read_pairs_M", "Read pairs (millions)", "Sequencing depth"), (2.3, 2.2), -0.3),
           ("B", lambda g: g[0, 1], strip("uniq_pct", "Uniquely mapped reads (%)", "Unique mapping"), (2.3, 2.2), -0.3),
           ("C", lambda g: g[0, 2], strip("reverse_pct", "Gene counts on reverse strand (%)", "Strandedness"), (2.3, 2.2), -0.3),
           ("D", lambda g: g[1, :2], drawD, (4.6, 2.6), -0.1)])

# ============================================================ Figure S2. Coverage measurement
def figureS2():
    C = pd.read_csv(os.path.join(OUT, "coverage", "coverage_from_masks.csv")); P = pd.read_csv(os.path.join(OUT, "coverage", "photo_check", "photo_vs_mask_coverage.csv"))
    C = C[C.donor.str.startswith("D")]; P = P[P.donor.str.startswith("D")]   # the photo check also scored other hearts (R04-R09), which are not study donors
    OVD = ["D22", "D41", "D06", "D14"]   # two typical hearts (top row) and the two largest anterior disagreements, in opposite directions (bottom row)
    KIND = {"D22": "typical", "D41": "typical", "D06": "large gap", "D14": "large gap"}
    def drawC(fig, sp):
        ax = fig.add_subplot(sp); ax.plot([30, 100], [30, 100], color=AXIS, lw=0.6, zorder=0); txt = []
        for side, mk, fill in (("ant", "o", INK2), ("pos", "s", "white")):
            d = P[[f"{side}_mask_cov", f"{side}_photo_cov"]].dropna(); r = np.corrcoef(d.iloc[:, 0], d.iloc[:, 1])[0, 1]
            ax.scatter(d.iloc[:, 1], d.iloc[:, 0], s=11, marker=mk, facecolor=fill, edgecolor=INK2, linewidth=0.6, zorder=3); txt.append(f"{'Anterior' if side == 'ant' else 'Posterior'}: r = {r:.2f}, n = {len(d)}")
        print("S2A:", "; ".join(txt))
        ax.set_xlabel("Coverage from photograph colour (%)"); ax.set_ylabel("Coverage from the masks (%)"); ax.set_xlim(30, 100); ax.set_ylim(30, 100); ax.set_aspect("equal"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        for dn in OVD:   # the four hearts shown in panel B
            r = P[P.donor == dn].iloc[0]; ox, oy = {"D22": (-26, 14), "D41": (-22, -10), "D06": (6, -14), "D14": (-14, 16)}[dn]   # set by hand, clear of the data
            ax.annotate(dn, (r.ant_photo_cov, r.ant_mask_cov), xytext=(ox, oy), textcoords="offset points", ha="right" if ox < 0 else "left", va="center", fontsize=6, color=INK,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=INK2, shrinkA=1, shrinkB=2.5))
        ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc=INK2, mec=INK2, ms=4, label="anterior"), Line2D([], [], marker="s", ls="none", mfc="white", mec=INK2, ms=4, label="posterior")], loc="lower right", fontsize=6)
        ax.set_title("\n".join(txt), loc="left", fontsize=7, fontweight="normal", color=INK2); return ax
    src("FigureS2A", P[["donor", "ant_mask_cov", "ant_photo_cov", "pos_mask_cov", "pos_photo_cov", "ant_pixel_agreement", "pos_pixel_agreement"]])
    def drawD(fig, sp, strip=True):
        # one row of four in the composite (panel C); 2 x 2 in the standalone panel file
        sub = sp.subgridspec(1, 4, wspace=0.08) if strip else sp.subgridspec(2, 2, wspace=0.06, hspace=0.28); first = None
        for j, dn in enumerate(OVD):
            a = fig.add_subplot(sub[0, j] if strip else sub[j // 2, j % 2]); im = Image.open(os.path.join(OUT, "coverage", "photo_check", "overlays", f"{dn}_Anterior.jpg")); a.imshow(im); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]
            # mask coverage from coverage_from_masks.csv (ant_cov_sum, the value the paper uses: D06 73.32, shown as 73 %), not the photo check's union-inside value (73.5)
            r = P[P.donor == dn].iloc[0]; mcov = C.set_index("donor").loc[dn, "ant_cov_sum"]; a.set_title(f"{dn} anterior: {KIND[dn]}\nmasks {f95._half_up(mcov, 0)} %, colour {f95._half_up(r.ant_photo_cov, 0)} %", fontsize=6, fontweight="normal", color=INK2, pad=2); first = first or a
        if strip: first.text(0, -0.06, "blue: ventricular outline; white: drawn exposed-myocardium masks; red tint: pixels the colour classifier calls myocardium", transform=first.transAxes, fontsize=5.8, color=INK2, va="top")
        else: fig.axes[-1].text(-1.03, -0.06, "blue: ventricular outline; white: drawn exposed-myocardium masks;\nred tint: pixels the colour classifier calls myocardium", transform=fig.axes[-1].transAxes, fontsize=5.8, color=INK2, va="top")
        return first
    # panel A: mask-derived coverage against photograph colour
    # panel B, anterior against posterior coverage (mask-derived), quoted in the Results (r 0.76 in the 38 transcriptome donors)
    MK = pd.read_csv(os.path.join(OUT, "donor_metadata_masks.csv"), index_col=0)
    MK["transcriptome"] = MK.in_rna.astype(str).str.lower().isin(["true", "1", "1.0", "y", "yes"]) & (MK.index != "D55")
    AP = MK[["efc_ant", "efc_post", "transcriptome"]].dropna(subset=["efc_ant", "efc_post"]).rename(columns={"efc_ant": "anterior_pct", "efc_post": "posterior_pct"})
    AP.index.name = "donor"; src("FigureS2C", AP.reset_index())
    rAll = np.corrcoef(AP.anterior_pct, AP.posterior_pct)[0, 1]; T = AP[AP.transcriptome]; rT = np.corrcoef(T.anterior_pct, T.posterior_pct)[0, 1]
    assert len(T) == 38 and len(AP) == 55, (len(T), len(AP))
    print(f"S2C: anterior vs posterior r {rT:.2f} (n {len(T)} transcriptome donors); r {rAll:.2f} (n {len(AP)} all donors with masks)")
    def drawAP(fig, sp):
        ax = fig.add_subplot(sp); ax.plot([30, 100], [30, 100], color=AXIS, lw=0.6, zorder=0)
        O = AP[~AP.transcriptome]
        ax.scatter(O.posterior_pct, O.anterior_pct, s=11, marker="o", facecolor="white", edgecolor=INK2, linewidth=0.6, zorder=3)
        ax.scatter(T.posterior_pct, T.anterior_pct, s=11, marker="o", facecolor=INK2, edgecolor=INK2, linewidth=0.6, zorder=3)
        ax.set_xlabel("Posterior coverage (%)"); ax.set_ylabel("Anterior coverage (%)"); ax.set_xlim(30, 100); ax.set_ylim(30, 100); ax.set_aspect("equal"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.set_title(f"Transcriptome donors: r = {rT:.2f}, n = {len(T)}\nAll donors with masks: r = {rAll:.2f}, n = {len(AP)}", loc="left", fontsize=7, fontweight="normal", color=INK2)
        ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc=INK2, mec=INK2, ms=4, label="transcriptome donor"), Line2D([], [], marker="o", ls="none", mfc="white", mec=INK2, ms=4, label="other donor")], loc="lower right", fontsize=6)
        return ax
    # A mask vs photograph colour; B anterior vs posterior; C the four overlays as one row
    build("FigureS2_coverage_measurement", (7.2, 6.0), dict(nrows=2, ncols=2, width_ratios=[1, 1], height_ratios=[1, 0.55]),
          [("A", lambda g: g[0, 0], drawC, (2.8, 2.8), -0.25), ("B", lambda g: g[0, 1], drawAP, (2.8, 2.8), -0.25),
           ("C", lambda g: g[1, :], drawD, (3.6, 4.6), -0.02)])

# ============================================================ Figure S4. Coverage sensitivity, gene programs
COV_SETS = ["INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "COMPLEMENT", "Macrophage_markers", "Tcell_markers",
           "EPITHELIAL_MESENCHYMAL_TRANSITION", "TGF_BETA_SIGNALING", "FIBROSIS_curated", "Fibroblast_markers", "ELECTRICAL_curated", "OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM"]
def figureS4():
    cv = os.path.join(OUT, "coverage"); M = pd.read_csv(os.path.join(cv, "coverage_program_tests_masks.csv"))
    SD_ = pd.read_csv(os.path.join(OUT, "sensitivity", "programs_without_structural_disease.csv"))
    # mask-derived coverage only
    V = [("Anterior (primary)", M, "efc_ant", False, None), ("Anterior, + BMI", M, "efc_ant", True, None), ("Posterior", M, "efc_post", False, None),
         (f"Anterior, without structural\nheart disease (n {int(SD_[SD_.exposure == 'efc_ant'].n.iloc[0])})", SD_, "efc_ant", None, None)]
    rows = []
    for lab, D, ex, adj, kl in V:
        q = D[D.exposure == ex]
        if adj is not None: q = q[q.bmi_adjusted == adj]
        if kl is not None: q = q[q.label == kl]
        for _, r in q.iterrows(): rows.append(dict(variant=lab, tissue=r.tissue, n=r.n, set=r.set, stat=r.stat, perm_p=r.perm_p))
    R = pd.DataFrame(rows); R["signed_mlog10p"] = np.sign(R.stat) * -np.log10(R.perm_p); src("FigureS4", R)
    vmax = 2.0   # colour = signed -log10 permutation p (direction x strength of evidence), so darkness tracks significance whatever the set size; saturates at p 0.01
    print("S3: rows", len(R), "| p < 0.05:", R[R.perm_p < 0.05][["variant", "tissue", "set", "perm_p"]].to_string(index=False))
    standalone = [False]
    def matrix(tissue, show_y):
        def draw(fig, sp):
            standalone[0] = len(fig.axes) == 0 and fig.get_size_inches()[0] < 5; alone = len(fig.axes) == 0   # alone: a single-panel file, which needs its own row labels
            ax = fig.add_subplot(sp); q = R[R.tissue == tissue]
            for j, (lab, *_) in enumerate(V):
                for i, s in enumerate(COV_SETS):
                    r = q[(q.variant == lab) & (q.set == s)]
                    if len(r) == 0: continue
                    r = r.iloc[0]; ax.scatter(j, i, s=34, color=DIV(0.5 + 0.5 * np.clip(r.signed_mlog10p / vmax, -1, 1)), edgecolor=INK if r.perm_p < 0.05 else "none", linewidth=0.9, zorder=3)
            ax.set_xticks(range(len(V))); ax.set_xticklabels([v[0] for v in V], rotation=90, fontsize=6); ax.set_yticks(range(len(COV_SETS))); ax.set_yticklabels([NAMES.get(s, s) for s in COV_SETS] if show_y or alone else [])
            ax.set_xlim(-0.6, len(V) - 0.4); ax.set_ylim(len(COV_SETS) - 0.4, -0.6); ax.tick_params(length=0); [ax.spines[k].set_visible(False) for k in ("left", "bottom")]
            ax.axvline(2.5, color=AXIS, lw=0.5)   # all donors | without structural heart disease
            ax.set_title("Epicardial fat" if tissue == "EAT" else "Myocardium", loc="left", fontweight="normal", fontsize=7, color=EAT if tissue == "EAT" else MYO)
            if not show_y or standalone[0]:
                sm = plt.cm.ScalarMappable(cmap=DIV, norm=plt.Normalize(-vmax, vmax)); cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.02, shrink=0.5); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5.5, length=2)
                tv = [0.01, 0.05, 0.2]; cb.set_ticks([-np.log10(v) for v in tv] + [0] + [np.log10(v) for v in tv[::-1]]); cb.set_ticklabels([f"{v:g}" for v in tv] + ["1"] + [f"{v:g}" for v in tv[::-1]])
                cb.set_label("Permutation p (green: higher, purple: lower\nwith coverage)" + ("; black ring: p < 0.05" if (R.perm_p < 0.05).any() else ""), fontsize=5.8)   # ring note only when a ring is drawn
            return ax
        return draw
    build("FigureS4_coverage_sensitivity_gene_programs", (7.2, 5.4), dict(nrows=1, ncols=2, width_ratios=[1, 1], wspace=0.08),
          [("A", lambda g: g[0, 0], matrix("EAT", True), (4.0, 5.0), -0.5), ("B", lambda g: g[0, 1], matrix("myocardium", False), (3.2, 5.0), -0.02)])

# ============================================================ Figure S3. BMI sensitivity
def figureS3():
    rn = os.path.join(OUT, "rna"); infl = "DE_qcpass39_influence_"
    A = [("Primary, DESeq2 (n 39)", "DE_qcpass39_primary", None), ("All 40 fat libraries (D55 added)", "DE_primary", None), ("T2T-CHM13, all 40 fat libraries", "DE_chm13", "DE_primary"),
         ("+ hypertension and CAD (n 37)", "DE_qcpass39_htn_cad_assumed", None), ("Without D57 (n 38)", infl + "without_D57_n_38_", None),
         ("Without D57 and D10 (n 37)", infl + "without_the_three_donors_with_BMI_41_n_36_", None), ("BMI capped at 40 (n 39)", infl + "BMI_capped_at_40_n_39_", None),
         ("Rank of BMI (n 39)", infl + "rank_of_BMI_n_39_", None), ("Log BMI (n 39)", infl + "log_BMI_n_39_", None)]
    # file "without_the_three_donors_with_BMI_41_n_36": name kept from the 40-donor run; in the 39-donor set it removes D57 and D10 (n 37; 28_rna_influence.log)
    rows = []
    for t in "AM":
        P0 = pd.read_csv(os.path.join(rn, f"DE_qcpass39_primary_{t}.csv")).set_index("ensembl")
        for lab, f, ref in A:
            if t == "M" and f in ("DE_primary", "DE_chm13"): continue   # the n 40 runs include D55's failed myocardial library, so they are shown for epicardial fat only
            D = pd.read_csv(os.path.join(rn, f"{f}_{t}.csv")).set_index("ensembl"); R0 = pd.read_csv(os.path.join(rn, f"{ref}_{t}.csv")).set_index("ensembl") if ref else P0
            cm = D.index.intersection(R0.index); r = np.corrcoef(D.loc[cm, "stat"], R0.loc[cm, "stat"])[0, 1]
            rows.append(dict(analysis=lab, tissue=t, genes_fdr10=int((D.padj < 0.1).sum()), wald_r_with_reference=None if f == "DE_qcpass39_primary" else round(r, 3), reference="Ensembl, all 40 fat libraries" if ref else "primary (n 39)"))
    lv = {}; tis = None
    for line in open(os.path.join(rn, "28_rna_influence.log")):
        m = re.match(r"===== tissue ([AM])", line); tis = m.group(1) if m else tis
        m = re.match(r"limma-voom, n = 39: (\d+) genes", line)
        if m: lv[tis] = int(m.group(1))
    for t in "AM": rows.insert(1 if t == "A" else len(rows), dict(analysis="limma-voom (n 39)", tissue=t, genes_fdr10=lv[t], wald_r_with_reference=None, reference=""))
    G = pd.DataFrame(rows); src("FigureS3AB", G); print(G.to_string(index=False))
    order = [a[0] for a in A[:1]] + ["limma-voom (n 39)"] + [a[0] for a in A[1:]]
    def drawA(fig, sp):
        ax = fig.add_subplot(sp); y = np.arange(len(order))[::-1]
        for k, (t, c) in enumerate((("A", EAT), ("M", MYO))):
            for yy, a in zip(y, order):
                q = G[(G.analysis == a) & (G.tissue == t)]
                if len(q) == 0: continue   # myocardium not shown for the 40-library runs
                vv = int(q.genes_fdr10.iloc[0]); ax.barh(yy + (0.24 if k == 0 else -0.24), vv, height=0.44, color=c, alpha=0.85); ax.text(vv + 8, yy + (0.24 if k == 0 else -0.24), str(vv), va="center", fontsize=5.6, color=INK2)
        ax.set_yticks(y); ax.set_yticklabels(order); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("Genes associated with BMI, FDR < 0.1"); tidy(ax)
        ax.legend(handles=[Line2D([], [], marker="s", ls="none", color=EAT, ms=4, label="epicardial fat"), Line2D([], [], marker="s", ls="none", color=MYO, ms=4, label="myocardium")], loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=6); return ax
    def drawB(fig, sp):
        ax = fig.add_subplot(sp); oo = [a for a in order if a not in ("Primary, DESeq2 (n 39)", "limma-voom (n 39)")]; y = np.arange(len(oo))[::-1]
        for t, c, mk in (("A", EAT, "o"), ("M", MYO, "s")):
            pts = [(G[(G.analysis == a) & (G.tissue == t)].wald_r_with_reference.iloc[0], yy) for a, yy in zip(oo, y) if len(G[(G.analysis == a) & (G.tissue == t)])]
            ax.scatter([p_[0] for p_ in pts], [p_[1] for p_ in pts], s=16, marker=mk, color=c, zorder=3)
        ax.set_yticks(y); ax.set_yticklabels(oo); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlim(0.6, 1.0); tidy(ax)
        ax.set_xlabel("Correlation of per-gene Wald statistics\nwith the primary (CHM13: with Ensembl)")
        ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=EAT, ms=4, label="epicardial fat"), Line2D([], [], marker="s", ls="none", color=MYO, ms=4, label="myocardium")], loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=6); return ax
    bp = pd.read_csv(os.path.join(rn, "bmi_program_sample_permutation.csv")); sdz = pd.read_csv(os.path.join(OUT, "sensitivity", "programs_without_structural_disease.csv"))
    SETS = ["ADIPOGENESIS", "FATTY_ACID_METABOLISM", "OXIDATIVE_PHOSPHORYLATION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB"]
    C = pd.concat([bp[(bp.tissue == "EAT") & (bp.donors == "all 39") & bp.set.isin(SETS)].assign(analysis="all 39 donors").rename(columns={"mean_t": "stat", "mean_t_perm_p": "perm_p"})[["analysis", "n", "set", "stat", "perm_p"]],
                   sdz[(sdz.tissue == "EAT") & (sdz.exposure == "bmi") & sdz.set.isin(SETS)].assign(analysis="without structural heart disease")[["analysis", "n", "set", "stat", "perm_p"]]]); src("FigureS3C", C)
    def drawC(fig, sp):
        ax = fig.add_subplot(sp); vline(ax)
        for i, s in enumerate(SETS[::-1]):
            for k, (a, mk) in enumerate((("all 39 donors", "o"), ("without structural heart disease", "D"))):
                r = C[(C.analysis == a) & (C.set == s)].iloc[0]; ax.plot(r.stat, i + (0.14 if k == 0 else -0.14), marker=mk, ms=4.4, mfc=EAT if r.perm_p < 0.05 else "white", mec=EAT, mew=0.9, ls="none", zorder=3)
        ax.set_yticks(range(len(SETS))); ax.set_yticklabels([NAMES[s] for s in SETS[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); tidy(ax)
        n2 = int(C[C.analysis == "without structural heart disease"].n.iloc[0])
        ax.set_xlabel("Set statistic for BMI, epicardial fat"); ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=EAT, ms=4.4, label="all 39 donors"), Line2D([], [], marker="D", ls="none", mfc="white", mec=EAT, ms=4.4, label=f"without structural heart disease (n {n2})"),
                                                                              Line2D([], [], marker="o", ls="none", mfc=EAT, mec=EAT, ms=4.4, label="filled: donor-permutation p < 0.05")], loc="upper center", bbox_to_anchor=(0.45, -0.17), fontsize=5.8); return ax
    OL = pd.read_csv(os.path.join(OUT, "sensitivity", "obese_vs_lean_like_for_like.csv")); src("FigureS3D", OL)
    GL = {"PRIMARY": "BMI ≥ 30 vs < 25, age + sex (primary)", "(a)": "same, without the age term", "(b)": "BMI ≥ 25 vs < 25", "(c)": "BMI ≥ 30 vs < 25, without D57 and D10"}
    AN = [(a, mk, next(v for k, v in GL.items() if a.startswith(k))) for a, mk in zip(OL.analysis.unique(), ("o", "s", "^", "D"))]; SO = [s for s in SETS if s in set(OL.set)]
    def drawD(fig, sp):
        ax = fig.add_subplot(sp); vline(ax)
        for i, s in enumerate(SO[::-1]):
            for k, (a, mk, _) in enumerate(AN):
                r = OL[(OL.analysis == a) & (OL.set == s)].iloc[0]; ax.plot(r.z, i + 0.27 - 0.18 * k, marker=mk, ms=4, mfc=EAT if r.perm_p < 0.05 else "white", mec=EAT, mew=0.8, ls="none", zorder=3)
        ax.set_yticks(range(len(SO))); ax.set_yticklabels([NAMES[s] for s in SO[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); tidy(ax)
        lab = {a: f"{l} ({int(OL[OL.analysis == a].n_obese.iloc[0])} vs {int(OL[OL.analysis == a].n_lean.iloc[0])})" for a, _, l in AN}
        ax.set_xlabel("Group contrast, epicardial fat\n(z against the label-permutation null)")
        ax.legend(handles=[Line2D([], [], marker=mk, ls="none", mfc="white", mec=EAT, ms=4, label=lab[a]) for a, mk, _ in AN] + [Line2D([], [], marker="o", ls="none", mfc=EAT, mec=EAT, ms=4, label="filled: permutation p < 0.05")], loc="upper center", bbox_to_anchor=(0.45, -0.17), fontsize=5.6); return ax
    # panel E, BMI by recorded covariate in the 39 transcriptome donors (the confounder screen quoted in the Results); it shows why
    # panel A's "+ hypertension and CAD" run exists. Difference = mean BMI with the condition minus without; Welch 95 % CI (Satterthwaite df) and Welch p.
    from scipy import stats as sst
    MD = pd.read_csv(os.path.join(OUT, "donor_metadata_masks.csv"), index_col=0)
    # donor_metadata_masks.csv codes D30 and D57 as cad = 0 (its "family history only" rule); in the paper "Y* (family)" is CAD = yes (the donor had CAD),
    # which is how Table 1 and the hypertension + CAD covariate run code them. Recode here so panel E agrees.
    MD.loc[MD.index.isin(["D30", "D57"]), "cad"] = 1
    D39 = MD[MD.in_rna.astype(str).str.lower().isin(["true", "1", "1.0", "y", "yes"]) & (MD.index != "D55")]; assert len(D39) == 39, len(D39)
    COV = [("htn", "Hypertension", "yes", "no"), ("cad", "Coronary artery disease", "yes", "no"), ("diabetes", "Diabetes", "yes", "no"), ("smoker", "Smoking", "yes", "no"), ("sex", "Female sex", "female", "male")]
    er = []
    for col, lab, l1, l0 in COV:
        if col == "sex": g1 = D39[D39.sex.str.lower().str.startswith("f")].bmi; g0 = D39[D39.sex.str.lower().str.startswith("m")].bmi
        else: v = pd.to_numeric(D39[col], errors="coerce"); g1 = D39.bmi[v == 1]; g0 = D39.bmi[v == 0]
        d = g1.mean() - g0.mean(); s1, s0 = g1.var(ddof=1) / len(g1), g0.var(ddof=1) / len(g0); se = np.sqrt(s1 + s0)
        df = (s1 + s0) ** 2 / (s1 ** 2 / (len(g1) - 1) + s0 ** 2 / (len(g0) - 1)); q = sst.t.ppf(0.975, df)
        er.append(dict(covariate=lab, n_with=len(g1), n_without=len(g0), n_unknown=39 - len(g1) - len(g0), bmi_with=round(g1.mean(), 2), bmi_without=round(g0.mean(), 2),
                       difference=round(d, 2), ci_low=round(d - q * se, 2), ci_high=round(d + q * se, 2), welch_p=round(sst.ttest_ind(g1, g0, equal_var=False).pvalue, 4)))
    E = pd.DataFrame(er); ra, pa = sst.pearsonr(D39.age.astype(float), D39.bmi.astype(float))
    E = pd.concat([E, pd.DataFrame([dict(covariate="Age (Pearson r with BMI)", n_with=39, difference=round(ra, 3), welch_p=round(pa, 4))])], ignore_index=True)
    src("FigureS3E", E); print(E.to_string(index=False))
    def drawE(fig, sp):
        ax = fig.add_subplot(sp); vline(ax); B = E.iloc[:len(COV)]
        for i, r in enumerate(B.iloc[::-1].itertuples()):
            ax.plot([r.ci_low, r.ci_high], [i, i], color=INK2, lw=0.9, zorder=2)
            ax.plot(r.difference, i, marker="o", ms=4.4, mfc=INK2 if r.welch_p < 0.05 else "white", mec=INK2, mew=0.9, ls="none", zorder=3)
            ax.text(1.02, i, f"p {r.welch_p:.3f}" if r.welch_p < 0.1 else f"p {r.welch_p:.2f}", transform=ax.get_yaxis_transform(), va="center", fontsize=6, color=INK2)
        ax.set_yticks(range(len(B))); ax.set_yticklabels([f"{r.covariate} ({int(r.n_with)} vs {int(r.n_without)})" for r in B.iloc[::-1].itertuples()]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); tidy(ax)
        ax.set_xlabel("Difference in BMI, with minus without (kg/m², 95 % CI)")
        ax.set_title(f"Transcriptome donors, n = 39; age: r = {ra:+.2f}, p {pa:.2f}\nfilled: Welch p < 0.05", loc="left", fontsize=7, fontweight="normal", color=INK2); return ax
    build("FigureS3_BMI_sensitivity", (7.2, 9.4), dict(nrows=3, ncols=2, hspace=0.62, wspace=1.05, height_ratios=[1, 1, 0.62]),
          [("A", lambda g: g[0, 0], drawA, (3.4, 3.2), -0.9), ("B", lambda g: g[0, 1], drawB, (3.4, 3.2), -0.9), ("C", lambda g: g[1, 0], drawC, (3.4, 3.4), -0.75), ("D", lambda g: g[1, 1], drawD, (3.4, 3.4), -0.75),
           ("E", lambda g: g[2, 0], drawE, (3.6, 2.0), -0.9)])

# ============================================================ Figure S6. Myocardium and BMI
def figureS6():
    bp = pd.read_csv(os.path.join(OUT, "rna", "bmi_program_sample_permutation.csv")); bp = bp[bp.tissue == "myocardium"]
    order = ["OXIDATIVE_PHOSPHORYLATION", "ADIPOGENESIS", "FATTY_ACID_METABOLISM", "EPITHELIAL_MESENCHYMAL_TRANSITION", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "TNFA_SIGNALING_VIA_NFKB"]
    sets = [("all 39", "o", "all 39 donors"), ("without D57", "s", "without D57 (BMI 48.8)"), ("without D57 and D10", "^", "without D57 and D10 (BMI > 41)")]
    src("FigureS6A", bp[bp.set.isin(order)][["donors", "n", "set", "n_genes", "mean_t", "mean_t_perm_p", "ES", "ES_perm_p"]])
    def drawA(fig, sp):
        ax = fig.add_subplot(sp); vline(ax)
        for i, s in enumerate(order[::-1]):
            for k, (key, mk, _) in enumerate(sets):
                r = bp[(bp.donors == key) & (bp.set == s)].iloc[0]; ax.plot(r.mean_t, i + (1 - k) * 0.24, marker=mk, ms=4.6, mfc=MYO if r.mean_t_perm_p < 0.05 else "white", mec=MYO, mew=0.9, ls="none", zorder=3)
            r0 = bp[(bp.donors == "all 39") & (bp.set == s)].iloc[0]; ax.text(1.0, i, ptxt(r0.mean_t_perm_p), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=5.8, color=INK2)
        ax.set_yticks(range(len(order))); ax.set_yticklabels([NAMES[s] for s in order[::-1]]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); tidy(ax)
        ax.set_xlabel("Set statistic for BMI, myocardium\n(mean t of the set − mean t of all genes)"); x0, x1 = ax.get_xlim(); ax.set_xlim(x0, x1 + 0.55 * (x1 - x0))
        ax.legend(handles=[Line2D([], [], marker=mk, ls="none", mfc="white", mec=MYO, ms=4.6, label=lab) for _, mk, lab in sets] + [Line2D([], [], marker="o", ls="none", mfc=MYO, mec=MYO, ms=4.6, label="filled: donor-permutation p < 0.05")], loc="upper center", bbox_to_anchor=(0.45, -0.14), ncol=2, fontsize=5.8)
        ax.text(1.0, len(order) - 0.45, "all 39", transform=ax.get_yaxis_transform(), ha="right", va="bottom", fontsize=5.6, color=MUTED)
        return ax
    S = pd.read_csv(os.path.join(FD, "myocardium_cardiomyocyte_oxphos_scores.csv")); src("FigureS6BC", S)
    def scat(x, y, xl, yl, title):
        def draw(fig, sp):
            ax = fig.add_subplot(sp); r, lo, hi, n = rci(S[x].values, S[y].values); p = pd.Series(S[x]).corr(S[y]); fitline(ax, S[x].values, S[y].values, MYO)
            from scipy.stats import pearsonr; pv = pearsonr(S[x], S[y])[1]
            ax.scatter(S[x], S[y], s=14, color=MYO, alpha=0.85, edgecolor="white", linewidth=0.4, zorder=3); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
            # D10 is an outlier in the myocardial library (lowest cardiomyocyte and OXPHOS scores; most extreme myocardial sample on PC1, 26_d55a_check.log): r is also given without it
            o = S[S.donor != "D10"]; r2 = np.corrcoef(o[x], o[y])[0, 1]; d10 = S[S.donor == "D10"].iloc[0]; ax.annotate("D10", (d10[x], d10[y]), xytext=(4, 2), textcoords="offset points", fontsize=5.6, color=INK)
            ax.set_title(title, loc="left", fontweight="normal", fontsize=7, pad=16); ax.text(0, 1.015, f"r = {r:+.2f} ({lo:+.2f} to {hi:+.2f}), {ptxt(pv)}, n = {n}; without D10: r = {r2:+.2f}", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.6, color=INK2)
            print(f"S6 {x} vs {y}: r {r:+.2f}; without D10 {r2:+.2f}"); return ax
        return draw
    build("FigureS6_myocardium_and_BMI", (7.2, 4.8), dict(nrows=2, ncols=2, width_ratios=[1.5, 1], hspace=0.75, wspace=0.45),
          [("A", lambda g: g[:, 0], drawA, (4.0, 4.4), -0.55),
           ("B", lambda g: g[0, 1], scat("bmi", "cardiomyocyte_score", "BMI (kg/m²)", "Cardiomyocyte marker score (z)", "Cardiomyocyte markers vs BMI"), (2.6, 2.1), -0.3),
           ("C", lambda g: g[1, 1], scat("cardiomyocyte_score", "oxphos_score", "Cardiomyocyte marker score (z)", "OXPHOS score (z)", "Cardiomyocyte markers vs OXPHOS"), (2.6, 2.1), -0.3)])

# ============================================================ Figure S9. Coupling between tissues
def figureS9():
    T = pd.read_csv(os.path.join(OUT, "coverage", "cross_tissue_coupling_masks.csv")); src("FigureS9A", T)
    ER = list(dict.fromkeys(T.eat)); MC = list(dict.fromkeys(T.myo)); vmax = 0.7
    NM = dict(NAMES, NPPA_NPPB="NPPA + NPPB (stress)")
    def drawA(fig, sp):
        ax = fig.add_subplot(sp)
        for i, e in enumerate(ER):
            for j, m in enumerate(MC):
                r = T[(T.eat == e) & (T.myo == m)].iloc[0]; ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color=DIV(0.5 + 0.5 * np.clip(r.r / vmax, -1, 1)), ec="white", lw=1.2))
                strong = r.bg_share < 0.05; ax.text(j, i, f"{r.r:+.2f}", ha="center", va="center", fontsize=6, color=INK if abs(r.r) < 0.45 else "white", fontweight="bold" if strong else "normal")
        ax.set_xlim(-0.5, len(MC) - 0.5); ax.set_ylim(len(ER) - 0.5, -0.5); ax.set_xticks(range(len(MC))); ax.set_xticklabels([NM.get(m, m) for m in MC], rotation=35, ha="right"); ax.set_yticks(range(len(ER))); ax.set_yticklabels([NM.get(e, e) for e in ER])
        ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]; ax.set_ylabel("Epicardial fat score", color=EAT); ax.set_xlabel("Myocardial score", color=MYO)
        sm = plt.cm.ScalarMappable(cmap=DIV, norm=plt.Normalize(-vmax, vmax)); cb = fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02, shrink=0.7); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5.5, length=2); cb.set_label("r within donors (n 39)", fontsize=6)
        ax.text(0, 1.02, "bold: |r| larger than in 95 % of 2,000 random myocardial gene sets of the same size", transform=ax.transAxes, fontsize=5.8, color=INK2); return ax
    # B: robustness table of the 29d log, section (3)
    rows, cols, on = [], None, False
    for line in open(os.path.join(OUT, "coverage", "29d_scores_coupling_masks.log")):
        if line.startswith("##### (3)"): on = True; continue
        if not on: continue
        if line.strip().startswith("adjustment"): cols = line.split()[1:]; continue
        vals = re.findall(r"([-+]\d\.\d\d) \(n (\d+), p ([\d.]+)\)", line)
        if cols and len(vals) == len(cols): lab = line[:49].strip(); rows += [dict(adjustment=lab, myocardial_score=c, partial_r=float(r), n=int(n), p=float(p)) for c, (r, n, p) in zip(cols, vals)]
    B = pd.DataFrame(rows); src("FigureS9B", B); ADJ = list(dict.fromkeys(B.adjustment)); print(f"S9B: {len(ADJ)} adjustments x {len(cols)} scores")
    CN = {"INFLAMMATORY_RESPONSE": "Inflammatory", "FIBROSIS_curated": "Fibrosis genes", "EMT": "EMT", "ELECTRICAL_curated": "Electrical genes", "OXPHOS": "OXPHOS"}
    def drawB(fig, sp):
        sub = sp.subgridspec(1, len(cols), wspace=0.12); first = None
        for j, c in enumerate(cols):
            a = fig.add_subplot(sub[0, j]); q = B[B.myocardial_score == c].set_index("adjustment").reindex(ADJ); y = np.arange(len(ADJ))[::-1]; vline(a)
            for yy, (_, r) in zip(y, q.iterrows()): a.plot(r.partial_r, yy, marker="o", ms=3.8, mfc=MYO if r.p < 0.05 else "white", mec=MYO, mew=0.8, ls="none", zorder=3)
            a.set_xlim(-0.8, 0.8); a.set_xticks([-0.5, 0, 0.5]); a.set_yticks(y); a.set_yticklabels(ADJ if j == 0 else []); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False); tidy(a)
            a.set_title(CN.get(c, c), fontsize=6.3, fontweight="normal", color=INK2); first = first or a
            if j == len(cols) // 2: a.set_xlabel("Partial r with the epicardial fat inflammatory-response score (filled: p < 0.05)")
        return first
    build("FigureS9_coupling_matrix_and_robustness", (7.2, 6.4), dict(nrows=2, ncols=1, height_ratios=[1, 1.05], hspace=0.8),
          [("A", lambda g: g[0, 0], drawA, (5.6, 3.0), -0.45), ("B", lambda g: g[1, 0], drawB, (7.2, 3.0), -0.02)])

# ============================================================ Figure S5. Metabolomics quality control
def figureS5():
    td = os.path.join(OUT, "targeted"); fails = []
    for line in open(os.path.join(td, "31_targeted_sample_qc.log")):
        m = re.match(r"===== metab myo: samples more than 8-fold below the median sample: (\d+) \[(.*)\]", line)
        if m: fails = re.findall(r"'(\w+)'", m.group(2))
    print("S5A: failed injections", fails)
    def inj(tissue, c):
        I = pd.read_csv(os.path.join(td, f"metab_{tissue}_injections.csv")); src(f"FigureS5{'A' if tissue == 'myo' else 'B'}", I)
        def draw(fig, sp):
            ax = fig.add_subplot(sp); s = I[I.type == "sample"]; bad = s["sample"].isin(fails)
            ax.scatter(s.order[~bad], s["median"][~bad], s=12, color=c, alpha=0.85, edgecolor="white", linewidth=0.3, zorder=3, label="donor samples")
            if bad.any(): ax.scatter(s.order[bad], s["median"][bad], s=18, marker="x", color=INK, lw=0.9, zorder=4, label=f"failed injections ({int(bad.sum())}, excluded)")
            for t, mk, lab in (("QC", "D", "pooled QC"), ("NIST", "s", "NIST plasma")):
                q = I[I.type == t]; ax.scatter(q.order, q["median"], s=11, marker=mk, facecolor="white", edgecolor=MUTED, linewidth=0.7, zorder=3, label=lab)
            ax.set_yscale("log"); ax.set_xlabel("Injection order"); ax.set_ylabel("Sample median relative to\npooled QC (log scale)"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
            ax.set_title(f"Targeted metabolomics, {'myocardium' if tissue == 'myo' else 'epicardial fat'}", loc="left", fontweight="normal", fontsize=7); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=5.6, frameon=False); return ax
        return draw
    RM = pd.read_csv(os.path.join(FD, "untargeted_run_medians.csv")); QS = pd.read_csv(os.path.join(FD, "untargeted_qc_sd.csv")); src("FigureS5C", RM); src("FigureS5D", QS)
    def drawC(fig, sp):
        sub = sp.subgridspec(2, 1, hspace=0.15); first = None
        for k, mode in enumerate(("POS", "NEG")):
            a = fig.add_subplot(sub[k, 0]); q = RM[(RM.tissue == "EAT") & (RM["mode"] == mode)]
            for col, mc, lab in (("median_before", MUTED, "before"), ("median_after", EAT, "after drift correction")):
                s_ = q[q.type == "sample"]; qc = q[q.type == "QC"]
                a.scatter(s_.idx, s_[col], s=6, color=mc, alpha=0.35, linewidth=0, zorder=2); a.plot(qc.idx, qc[col], marker="D", ms=3.2, color=mc, lw=0.8, mfc="white" if col == "median_before" else mc, zorder=3, label=f"pooled QC, {lab}")
            a.set_ylabel(f"{'Positive' if mode == 'POS' else 'Negative'} mode", fontsize=7); a.grid(color=GRID, lw=0.4); a.set_axisbelow(True)
            if k == 0: a.set_title("Untargeted, epicardial fat: median log2\nintensity per run (faint points: donor samples)", loc="left", fontweight="normal", fontsize=7); h_, l_ = a.get_legend_handles_labels(); a.set_xticklabels([]); first = a
            else: a.set_xlabel("Injection order"); a.legend(h_, l_, loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=2, fontsize=5.6, frameon=False)
        return first
    def drawD(fig, sp):
        ax = fig.add_subplot(sp); pos = []; data = []; cols_ = []
        for k, (t, c) in enumerate((("EAT", EAT), ("myo", MYO))):
            q = QS[QS.tissue == t]
            for j, (col, lab) in enumerate((("qc_sd_before", "before"), ("qc_sd_after", "after"))): data.append(q[col].values); pos.append(k * 2.6 + j); cols_.append((c, j))
        bp_ = ax.boxplot(data, positions=pos, widths=0.7, showfliers=False, patch_artist=True, medianprops=dict(color=INK, lw=0.9), whiskerprops=dict(color=MUTED, lw=0.6), capprops=dict(color=MUTED, lw=0.6))
        for b, (c, j) in zip(bp_["boxes"], cols_): b.set(facecolor=c if j else "white", edgecolor=c, alpha=0.8 if j else 1, lw=0.8)
        for p_, d in zip(pos, data): ax.text(p_, np.median(d) + 0.004, f"{np.median(d):.3f}", ha="center", va="bottom", fontsize=5.6, color=INK2, bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85))
        ax.set_xticks(pos); ax.set_xticklabels(["before", "after"] * 2); ax.set_ylabel("Pooled-QC SD per feature (log2)"); tidy(ax, "y")
        ax.text(0.5, -0.2, "Epicardial fat", transform=ax.get_xaxis_transform(), ha="center", color=EAT, fontsize=6.5); ax.text(3.1, -0.2, "Myocardium", transform=ax.get_xaxis_transform(), ha="center", color=MYO, fontsize=6.5)
        ax.set_title("Pooled-QC precision, untargeted", loc="left", fontweight="normal", fontsize=7); return ax
    var = []
    for fn in ("67_untargeted_normalisation_check.log", "67b_raw_scale_then_log.log"):
        for line in open(os.path.join(OUT, "annotation", fn)):
            m = re.match(r"([A-H]) (.+?)\s+features (\d+) \| nominal (\d+) \(perm p ([\d.]+)\) \| LPC/LPE set statistic ([-\d.]+) \(perm p ([\d.]+)\)", line)
            if m and m.group(1) not in [v["variant"] for v in var]: var.append(dict(variant=m.group(1), description=m.group(2).strip(), features=int(m.group(3)), nominal=int(m.group(4)), nominal_perm_p=float(m.group(5)), lpc_lpe_set_statistic=float(m.group(6)), set_perm_p=float(m.group(7))))
    Vv = pd.DataFrame(var); Vv = pd.concat([Vv[Vv.variant == "H"], Vv[Vv.variant != "H"]])
    # row H is the primary pipeline: show the primary run's own results (script 41c nominal count and p, as in Fig S7B; script 64 set test, as in Fig S8D),
    # so the same analysis carries the same numbers in every figure; the other rows are the variant runs of scripts 67 / 67b
    um = pd.read_csv(os.path.join(OUT, "untargeted", "untargeted_summary_masks.csv")); r41 = um[um.analysis.str.startswith("EAT: full table, drift corrected + quantile normalised; anterior coverage")].iloc[0]
    s64 = [re.match(r"UNTARGETED all donors with coverage\s+n (\d+) \| set statistic ([-\d.]+), permutation p ([\d.]+)", l) for l in open(os.path.join(OUT, "annotation", "64_lysophospholipid_structural_disease.log"))]; s64 = next(m for m in s64 if m)
    h = Vv.variant == "H"; assert int(Vv.loc[h, "nominal"].iloc[0]) == int(r41.nominal), "variant H and the primary run disagree on the nominal count"
    Vv.loc[h, ["nominal_perm_p", "lpc_lpe_set_statistic", "set_perm_p"]] = [float(r41.perm_p), float(s64.group(2)), float(s64.group(3))]
    # row C is the no-normalisation variant in the primary (raw-scale) order, as in Supporting Methods S6:
    # raw half-minimum fill -> raw QC-LOESS -> log2, quantile off; script 68 model M0 (500 permutations), in place of the log-first no-normalisation run of script 67.
    m68 = next(re.match(r"M0 ~ .+?n (\d+) \| nominal\s+(\d+) of (\d+) \(perm p ([\d.]+)\) \| LPC/LPE set statistic ([-\d.]+) \(perm p ([\d.]+)\)", l) for l in open(os.path.join(OUT, "annotation", "68_untargeted_composition_adjustment.log")) if l.startswith("M0 "))
    c = Vv.variant == "C"
    # nominal-count p from the primary run (41c "drift corrected, not quantile normalised"), as Fig S7E M0 does, so the analysis carries one p everywhere (68's own draw 0.010, 41c 0.014)
    u41c = um.set_index("analysis").loc["EAT: drift corrected, not quantile normalised; anterior coverage"]; assert int(u41c.nominal) == int(m68.group(2)), "41c and 68 disagree on the no-normalisation count"
    Vv.loc[c, ["description", "features", "nominal", "nominal_perm_p", "lpc_lpe_set_statistic", "set_perm_p"]] = ["LOESS raw -> no normalisation -> log2", int(m68.group(3)), int(m68.group(2)), float(u41c.perm_p), float(m68.group(5)), float(m68.group(6))]
    src("FigureS5E", Vv); print(Vv.to_string(index=False))
    # the 67 log labels A "primary" (the log-first order); H is the primary order of the paper, so A and G are relabelled
    desc = {"A": "log2 → LOESS → quantile (log-first order)", "G": "as A, features with ≤ 20 % imputed values", "H": "LOESS raw → quantile raw → log2 (primary)"}
    lab = lambda r: f"{r.variant}: {desc.get(r.variant, r.description.replace('->', '→'))}"
    def drawE(fig, sp):
        sub = sp.subgridspec(1, 3, wspace=0.08, width_ratios=[0.85, 1, 1]); y = np.arange(len(Vv))[::-1]   # first column left empty for the row labels
        a = fig.add_subplot(sub[0, 1]); a.barh(y, Vv.nominal, color=EAT, alpha=0.85, height=0.6)
        for yy, (_, r) in zip(y, Vv.iterrows()): a.text(r.nominal + 30, yy, f"{r.nominal:,} ({ptxt(r.nominal_perm_p)})", va="center", fontsize=5.6, color=INK2)
        a.axvline(0.05 * Vv.features.iloc[0], color=MUTED, lw=0.6, ls=(0, (2, 2))); a.set_yticks(y); a.set_yticklabels([lab(r) for _, r in Vv.iterrows()]); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
        a.set_xlim(0, 2300); a.set_xlabel("Features with P < 0.05 for coverage\n(dashed: 5 % expected by chance)"); tidy(a)
        b = fig.add_subplot(sub[0, 2]); vline(b)
        for yy, (_, r) in zip(y, Vv.iterrows()): b.plot(r.lpc_lpe_set_statistic, yy, marker="o", ms=4.4, mfc=EAT if r.set_perm_p < 0.05 else "white", mec=EAT, ls="none", zorder=3); b.text(0.2, yy, ptxt(r.set_perm_p), va="center", fontsize=5.6, color=INK2)
        b.set_yticks(y); b.set_yticklabels([]); b.tick_params(axis="y", length=0); b.spines["left"].set_visible(False); b.set_xlim(-3, 1); tidy(b); b.set_xlabel("LPC/LPE set statistic for coverage\n(filled: permutation p < 0.05)")
        a.set_title("Processing variants, untargeted epicardial fat, anterior coverage (n 44)", loc="left", fontweight="normal", fontsize=7, x=-0.85); return a
    build("FigureS5_metabolomics_quality_control", (7.2, 9.4), dict(nrows=3, ncols=2, height_ratios=[1, 1.1, 1], hspace=0.75, wspace=0.35),
          [("A", lambda g: g[0, 0], inj("myo", MYO), (3.4, 3.0), -0.25), ("B", lambda g: g[0, 1], inj("EAT", EAT), (3.4, 3.0), -0.25),
           ("C", lambda g: g[1, 0], drawC, (3.6, 3.4), -0.25), ("D", lambda g: g[1, 1], drawD, (3.0, 2.8), -0.25), ("E", lambda g: g[2, :], drawE, (7.2, 2.6), -1.3)])

# ============================================================ Figure S8. Untargeted annotation: lysophospholipid candidates
def figureS8():
    an = os.path.join(OUT, "annotation"); A = pd.read_csv(os.path.join(an, "EAT_untargeted_annotation_per_feature.csv")); Lg = pd.read_csv(os.path.join(an, "EAT_untargeted_candidates_long.csv"), low_memory=False)
    ly = Lg[Lg.sub_class.astype(str).str.contains("GP0105|GP0205")].copy(); ly["cls"] = np.where(ly.sub_class.str.contains("GP0105"), "LPC", "LPE")
    best = ly.assign(a=ly.ppm.abs()).sort_values("a").groupby("feature").first().reset_index()[["feature", "cls"]]
    MS = pd.read_csv(os.path.join(an, "EAT_lysophospholipid_MSE_check.csv")); conf = set(MS[MS.result == "confirmed"].feature)
    A = A.merge(best, on="feature", how="left"); A["mse_confirmed"] = A.feature.isin(conf); A["mlog10p"] = -np.log10(A["P.Value"])
    nlow = int(((A.cls.notna()) & (A["P.Value"] < 0.05) & (A.logFC < 0)).sum()); print(f"S8A: LPC/LPE candidates {A.cls.notna().sum()}, lower at P<0.05 {nlow}; MSE-confirmed {A.mse_confirmed.sum()}")
    src("FigureS8A", A[["feature", "mode", "mzmed", "rtmed", "logFC", "P.Value", "adj.P.Val", "cls", "mse_confirmed"]])
    def drawA(fig, sp):
        ax = fig.add_subplot(sp); o = A[A.cls.isna()]; ax.scatter(o.logFC, o.mlog10p, s=3, color=AXIS, alpha=0.6, linewidth=0, zorder=1, rasterized=True)
        for c, mk in (("LPC", "o"), ("LPE", "^")):
            q = A[A.cls == c]; ax.scatter(q.logFC, q.mlog10p, s=13, marker=mk, color=EAT, alpha=0.85, edgecolor="white", linewidth=0.3, zorder=3, label=f"{c} candidate ({len(q)})")
        q = A[A.mse_confirmed]; ax.scatter(q.logFC, q.mlog10p, s=34, marker="o", facecolor="none", edgecolor=INK, linewidth=0.8, zorder=4, label=f"head group confirmed by MSE ({len(q)})")
        ax.axhline(-np.log10(0.05), color=MUTED, lw=0.6, ls=(0, (2, 2))); vline(ax); ax.set_xlabel("log2 fold change per % anterior coverage"); ax.set_ylabel("−log10 P"); ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.text(0.02, 0.97, f"{len(A):,} features (grey: no LPC/LPE candidate)\n{nlow} of {int(A.cls.notna().sum())} LPC/LPE candidates lower at P < 0.05", transform=ax.transAxes, va="top", fontsize=5.8, color=INK2)
        ax.set_ylim(top=A.mlog10p.max() * 1.22); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=5.6); ax.set_title("Untargeted epicardial fat vs coverage (n 44)", loc="left", fontweight="normal", fontsize=7); return ax
    CS = pd.read_csv(os.path.join(an, "EAT_untargeted_class_summary.csv"))
    pick = pd.concat([CS[CS.level == "category"].sort_values("features_with_class", ascending=False),
                      CS[CS.cls.str.contains(r"\[GP01\]|\[GP02\]")], CS[CS.cls.str.contains(r"\[GP0105\]|\[GP0205\]")]]); src("FigureS8B", pick)
    def drawB(fig, sp):
        ax = fig.add_subplot(sp); y = np.arange(len(pick))[::-1]; hl = pick.cls.str.contains("GP0105|GP0205").values
        ax.barh(y, pick.share_nominal, color=[EAT if h else AXIS for h in hl], height=0.62)
        for yy, (_, r) in zip(y, pick.iterrows()): ax.text(r.share_nominal + 0.01, yy, f"{int(r.coverage_nominal_with_class)}/{int(r.features_with_class)}", va="center", fontsize=5.5, color=INK2, bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"), zorder=4)
        ov = pick.share_overall.iloc[0]; ax.axvline(ov, color=INK2, lw=0.7, ls=(0, (2, 2))); ax.text(ov, len(pick) - 0.3, f" all features {ov:.3f}", fontsize=5.6, color=INK2, va="bottom")
        lab = [re.sub(r"Monoacylglycerophospho(choline|ethanolamine)s", lambda m: "LPC (lysophosphatidylcholines)" if m.group(1) == "choline" else "LPE (lysophosphatidylethanolamines)", c) for c in pick.cls]
        ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=6); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlim(0, 1); tidy(ax)
        ax.set_xlabel("Share of the class's features\nassociated with coverage (P < 0.05)"); return ax
    ctl = pd.read_csv(os.path.join(an, "EAT_lysophospholipid_MSE_control.csv")); sc_ = MS[MS.result != "not scored"]
    k1, n1, k0, n0 = int((sc_.result == "confirmed").sum()), len(sc_), int((ctl.result == "confirmed").sum()), len(ctl); orr, pf = fisher_exact([[k1, n1 - k1], [k0, n0 - k0]])
    print(f"S8C: confirmed {k1}/{n1} vs control {k0}/{n0}; OR {orr:.1f}, Fisher p {pf:.3f}")
    src("FigureS8C", pd.DataFrame([dict(group="LPC/LPE candidates, scored", confirmed=k1, scored=n1), dict(group="control features, same retention window", confirmed=k0, scored=n0), dict(group="odds ratio, Fisher p", confirmed=round(orr, 2), scored=round(pf, 4))]))
    def drawC(fig, sp):
        ax = fig.add_subplot(sp); v = [100 * k1 / n1, 100 * k0 / n0]; ax.bar([0, 1], v, color=[EAT, AXIS], width=0.6)
        for x, vv, k, n in ((0, v[0], k1, n1), (1, v[1], k0, n0)): ax.text(x, vv + 1, f"{k} of {n}", ha="center", fontsize=6, color=INK2)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["LPC/LPE\ncandidates", "Other features,\nsame window"]); ax.set_ylabel("Diagnostic fragment co-elutes (%)"); ax.set_ylim(0, 40); tidy(ax, "y")
        ax.set_title(f"MSE head-group check\nodds ratio {orr:.1f}, Fisher {ptxt(pf)}", loc="left", fontweight="normal", fontsize=7); return ax
    rec = []
    for line in open(os.path.join(an, "64_lysophospholipid_structural_disease.log")):
        m = re.match(r"UNTARGETED (.+?)\s+n (\d+) \| set statistic ([-\d.]+), permutation p ([\d.]+) \| LPC/LPE features P<0.05 and lower: (\d+) of (\d+)", line)
        if m: rec.append(dict(donors=m.group(1).strip(), n=int(m.group(2)), set_statistic=float(m.group(3)), perm_p=float(m.group(4)), lower_nominal=int(m.group(5)), of=int(m.group(6))))
    R = pd.DataFrame(rec); src("FigureS8D", R); print(R.to_string(index=False))
    def drawD(fig, sp):
        ax = fig.add_subplot(sp); vline(ax); y = np.arange(len(R))[::-1]
        for yy, (_, r) in zip(y, R.iterrows()): ax.plot(r.set_statistic, yy, marker="o", ms=5, mfc=EAT if r.perm_p < 0.05 else "white", mec=EAT, ls="none"); ax.text(r.set_statistic, yy + 0.22, f"{r.set_statistic:.2f}, {ptxt(r.perm_p)}; {r.lower_nominal} of {r.of} lower", ha="center", fontsize=5.6, color=INK2)
        ax.set_yticks(y); ax.set_yticklabels([f"{d[0].upper() + d[1:]} (n {n})" for d, n in zip(R.donors, R.n)]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6, len(R) - 0.2); ax.set_xlim(-3.5, 0.5); tidy(ax)
        ax.set_xlabel("LPC/LPE set statistic\nfor coverage (88 features)"); ax.set_title("Set test, 1,000 coverage permutations", loc="left", fontweight="normal", fontsize=7); return ax
    build("FigureS8_untargeted_lysophospholipid_annotation", (7.2, 6.4), dict(nrows=2, ncols=2, width_ratios=[1.25, 1], height_ratios=[1.2, 0.8], hspace=0.75, wspace=1.05),
          [("A", lambda g: g[0, 0], drawA, (3.8, 3.2), -0.15), ("B", lambda g: g[0, 1], drawB, (3.4, 3.2), -1.0), ("C", lambda g: g[1, 0], drawC, (2.4, 2.4), -0.15), ("D", lambda g: g[1, 1], drawD, (3.4, 1.8), -1.0)])

if __name__ == "__main__":
    which = sys.argv[1:] or ["S1", "S2", "S3", "S4", "S5", "S6", "S8", "S9"]
    for k in which: globals()[f"figure{k}"](); print("done", k)
