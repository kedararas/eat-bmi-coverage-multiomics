"""Coverage, step 1: epicardial fat coverage from the MATLAB masks drawn on the heart photographs (the coverage values of every analysis).
For each donor folder in data/photos/ and each side (anterior, posterior): the GLOBAL mask ('<Side>-mask.mat', the ventricular surface below the
atrioventricular groove) and the REGIONAL masks (every other '<Side>...mat' file, exposed myocardium).
  coverage (cov_sum)          = 100 x (1 - sum of REGIONAL-mask pixels / GLOBAL-mask pixels)       <- the value used in every analysis
  coverage (cov_union_inside) = 100 x (1 - pixels of the union of REGIONAL masks inside GLOBAL / GLOBAL pixels), with the pixels of REGIONAL masks
                                outside the outline and the overlap between REGIONAL masks reported as checks.
Donor D16 has two mask sets; the unsuffixed set ('Anterior-mask', 'Posterior-mask' and their tissue masks) is used, the 'Anteriorv2'/'Posterior2' set is not.
Folders whose names start with R (other hearts, not study donors) are tabulated but not used.
Outputs: out/coverage/coverage_from_masks.csv (with the coverage values recorded in the donor workbook, both sheets, for comparison) and
         out/donor_metadata_masks.csv (out/donor_metadata.csv with anterior, posterior and average coverage replaced by the mask-derived values)."""
import os, re, sys, numpy as np, pandas as pd, h5py, openpyxl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *

def load_mask(f):
    with h5py.File(f, "r") as h:
        for ref in h["mask"][()].ravel():
            o = h[ref]
            if isinstance(o, h5py.Dataset) and dict(o.attrs).get("MATLAB_class") == b"logical": return o[()].astype(bool).T   # MATLAB rows x cols
    return None
def donor_id(d):
    m = re.match(r"\*?([DR])(\d+)-", d); return ("D%02d" if m.group(1) == "D" else "R%02d") % int(m.group(2))

rows = []
for d in sorted(os.listdir(PHOTO_DIR)):
    p = os.path.join(PHOTO_DIR, d)
    if not os.path.isdir(p): continue
    fs = sorted(f for f in os.listdir(p) if f.lower().endswith(".mat"))
    if not fs: continue
    if d.startswith("D16-"): fs = [f for f in fs if not re.match(r"(Anteriorv2|Posterior2)", f)]
    r = {"donor": donor_id(d), "folder": d}
    for side, k in (("Anterior", "ant"), ("Posterior", "pos")):
        g = [f for f in fs if re.match(side + r"[- ]mask", f, re.I)]; t = [f for f in fs if f.lower().startswith(side.lower()) and f not in g]
        if not g: continue
        G = load_mask(os.path.join(p, g[0])); ms = [load_mask(os.path.join(p, f)) for f in t]; ms = [m for m in ms if m is not None and m.shape == G.shape]
        T = np.zeros_like(G)
        for m in ms: T |= m
        hp = int(G.sum()); ts = int(sum(int(m.sum()) for m in ms))
        r.update({f"{k}_n_tissue": len(ms), f"{k}_heart_px": hp, f"{k}_tissue_px_sum": ts, f"{k}_cov_sum": round(100 * (1 - ts / hp), 2),
                  f"{k}_cov_union_inside": round(100 * (1 - int((T & G).sum()) / hp), 2), f"{k}_tissue_px_outside_heart": int((T & ~G).sum()),
                  f"{k}_tissue_overlap_px": ts - int(T.sum()), f"{k}_image_size": f"{G.shape[0]}x{G.shape[1]}"})
    rows.append(r)
C = pd.DataFrame(rows)
# values recorded in the donor workbook, both sheets (comparison only)
wb = openpyxl.load_workbook(DONOR_XLSX, read_only=True, data_only=True)
def sheet(name):
    R = list(wb[name].iter_rows(values_only=True)); h = next(i for i, r in enumerate(R) if r and str(r[0]).strip().upper() == "DONOR ID")
    H = [str(x).strip() if x is not None else f"col{j}" for j, x in enumerate(R[h])]
    return pd.DataFrame([r for r in R[h + 1:] if r[0] and re.match(r"D\d+", str(r[0]))], columns=H).set_index("DONOR ID")
for nm, sh in (("original", "Original - Table 1"), ("vein", "Vein Diagram - Table 1")):
    S = sheet(sh)
    for k, col in (("ant", "EAT COVERAGE ANTERIOR"), ("post", "EAT COVERAGE POSTERIOR")): C[f"recorded_{k}_{nm}"] = C.donor.map(pd.to_numeric(S[col], errors="coerce"))
C = C[["donor", "folder"] + [c for c in C.columns if c.startswith("ant_")] + [c for c in C.columns if c.startswith("pos_")] +
      ["recorded_ant_original", "recorded_ant_vein", "recorded_post_original", "recorded_post_vein"]]
C.to_csv(os.path.join(OUT_DIR, "coverage", "coverage_from_masks.csv"), index=False, lineterminator="\r\n")
# donor metadata with mask-derived coverage
md = pd.read_csv(os.path.join(OUT_DIR, "donor_metadata.csv"), index_col=0, keep_default_na=False, na_values=[""])
cm = C[C.donor.str.startswith("D")].set_index("donor")
md["efc_ant"] = cm.ant_cov_sum.reindex(md.index); md["efc_post"] = cm.pos_cov_sum.reindex(md.index); md["efc_avg"] = ((md.efc_ant + md.efc_post) / 2).round(3)
md.to_csv(os.path.join(OUT_DIR, "donor_metadata_masks.csv"), lineterminator="\r\n")
D = cm.index
print(f"mask folders {len(C)} (study donors {len(D)}) | donors with mask-derived anterior coverage in the metadata: {int(md.efc_ant.notna().sum())}")
for side, a, b in (("anterior", "ant_cov_sum", "recorded_ant_original"), ("posterior", "pos_cov_sum", "recorded_post_original")):
    x = cm[[a, b]].dropna(); dif = (x[a] - x[b]).abs()
    print(f"  {side}: equal to the recorded 'Original' value (2 decimals) for {int((dif < 0.005).sum())} of {len(x)}; within 1 point {int((dif <= 1).sum())}; differences > 2 points: {', '.join(x.index[dif > 2])}")
