"""Coverage, step 2: independent check of the coverage masks against the photographs (Figure S2).

For every donor folder in data/photos/ with masks:
  1. Pair the two starred photographs with the anterior and posterior mask sets (the pairing is not recorded in the files): the pairing is chosen by
     how well the GLOBAL outline separates coloured tissue from background, and the margin of that choice is reported.
  2. Inside the GLOBAL outline, classify each pixel as fat or exposed myocardium from its colour (CIE Lab, plus Lab relative to the image background).
     The classifier is a gradient-boosted tree trained on the mask labels of OTHER donors only (11-fold, grouped by donor), so each heart is scored by a
     rule that never saw its own masks.
  3. Compare photo-derived coverage with mask-derived coverage (anterior, posterior, whole heart) and report pixel-level disagreement:
     myocardium-coloured area outside the REGIONAL masks (possible missed tissue) and fat-coloured area inside them (possible over-drawing).
  4. Write an overlay per photograph for visual review.
Coverage = 100 x (1 - myocardium pixels / heart pixels). Whole heart is given two ways: mean of anterior and posterior (the donor-workbook definition) and pixel-pooled.
The heart outline itself is taken from the GLOBAL mask; it is checked only by the share of background-coloured pixels inside it.
D16 uses the unsuffixed mask set (see 05_coverage_from_masks.py). Folders R01-R09 (other hearts, not study donors) are processed and reported separately.
"""
import os, re, sys, csv, numpy as np, h5py
from PIL import Image, ImageOps, ImageDraw
from concurrent.futures import ProcessPoolExecutor
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
from scipy import ndimage as ndi

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
B = PHOTO_DIR; O = os.path.join(OUT_DIR, "coverage", "photo_check"); OV = os.path.join(O, "overlays")
os.makedirs(OV, exist_ok=True); K = 4; 

def load_mask(f):
    with h5py.File(f, "r") as h:
        for ref in h["mask"][()].ravel():
            o = h[ref]
            if isinstance(o, h5py.Dataset) and dict(o.attrs).get("MATLAB_class") == b"logical": return o[()].astype(bool).T   # MATLAB rows x cols
    return None

def lab(rgb):
    x = rgb.astype(np.float64) / 255.0; x = np.where(x > 0.04045, ((x + 0.055) / 1.055) ** 2.4, x / 12.92)
    M = np.array([[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750], [0.0193339, 0.1191920, 0.9503041]])
    xyz = x @ M.T / np.array([0.95047, 1.0, 1.08883]); f = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16 / 116)
    return np.stack([116 * f[..., 1] - 16, 500 * (f[..., 0] - f[..., 1]), 200 * (f[..., 1] - f[..., 2])], -1)

def donor_id(d):
    m = re.match(r"\*?([DR])(\d+)-", d); return ("D%02d" if m.group(1) == "D" else "R%02d") % int(m.group(2))

def side_masks(p, side):
    fs = sorted(f for f in os.listdir(p) if f.lower().endswith(".mat"))
    if os.path.basename(p).startswith("D16-"): fs = [f for f in fs if not re.match(r"(Anteriorv2|Posterior2)", f)]
    g = [f for f in fs if re.match(side + r"[- ]mask", f, re.I)]; t = [f for f in fs if f.lower().startswith(side.lower()) and f not in g]   # includes misspelt names, e.g. "Anterior tissu2-mask.mat"
    if not g: return None, None
    G = load_mask(os.path.join(p, g[0])); T = np.zeros_like(G)
    for f in t:
        m = load_mask(os.path.join(p, f))
        if m is not None and m.shape == G.shape: T |= m
    return G, T

def load_donor(d):
    p = os.path.join(B, d); out = {"folder": d, "donor": donor_id(d)}
    star = sorted(f for f in os.listdir(p) if f.startswith("*") and f.lower().endswith((".jpg", ".jpeg", ".png")))
    M = {s: side_masks(p, s) for s in ("Anterior", "Posterior")}
    if len(star) != 2 or any(M[s][0] is None for s in M): return None
    ims = {}
    for f in star:
        im = Image.open(os.path.join(p, f)); ori = im.getexif().get(274, 1); a = np.asarray(im.convert("RGB")); ims[f] = (a, ori)
    # pairing: chroma inside the outline minus chroma outside, for each photo x side
    sc = {}
    for f, (a, ori) in ims.items():
        L = lab(a[::K * 2, ::K * 2]); ch = np.hypot(L[..., 1], L[..., 2])
        for s in M:
            G = M[s][0]
            sc[(f, s)] = (ch[G[::K * 2, ::K * 2]].mean() - ch[~G[::K * 2, ::K * 2]].mean()) if G.shape == a.shape[:2] else -1e9
    a1 = sc[(star[0], "Anterior")] + sc[(star[1], "Posterior")]; a2 = sc[(star[1], "Anterior")] + sc[(star[0], "Posterior")]
    pair = {"Anterior": star[0], "Posterior": star[1]} if a1 >= a2 else {"Anterior": star[1], "Posterior": star[0]}
    out["chroma_margin"] = round(min(abs(a1 - a2), 999), 2); out["pair"] = pair; out["star"] = star; out["cand"] = {}
    for s in M:
        G, T = M[s]; T = T & G; G = G[::K, ::K]; T = T[::K, ::K]
        for f in star:
            a, ori = ims[f]
            if M[s][0].shape != a.shape[:2]: continue
            a = a[::K, ::K]; L = lab(a); bg = ~G & (L[..., 0] > np.percentile(L[..., 0][~G], 50)); ref = np.median(L[bg], 0)
            out["cand"][(s, f)] = dict(photo=f, ori=ori, rgb=a, G=G, T=T, L=L, ref=ref, order=star.index(f))
    if any((s, pair[s]) not in out["cand"] for s in M): return None
    out["sides"] = {s: out["cand"][(s, pair[s])] for s in M}
    return out

def feats(L, ref): return np.concatenate([L, L - ref], -1)

def overlay(dn, s, S, pred):
    a = S["rgb"].copy().astype(np.float64); G, T = S["G"], S["T"]; pm = np.zeros_like(G); pm[G] = pred
    a[pm] = 0.55 * a[pm] + 0.45 * np.array([255, 0, 0])                                   # predicted myocardium: red tint
    edge = lambda m: m & ~ndi.binary_erosion(m, iterations=2)
    a[edge(G)] = [0, 90, 255]; a[edge(T)] = [255, 255, 255]                              # heart outline blue, drawn tissue masks white
    im = Image.fromarray(a.astype(np.uint8)); im = ImageOps.exif_transpose(im) if S["ori"] == 1 else im.transpose({3: Image.ROTATE_180, 6: Image.ROTATE_270, 8: Image.ROTATE_90}.get(S["ori"], Image.ROTATE_270))
    im.thumbnail((640, 640)); im.save(os.path.join(OV, f"{dn}_{s}.jpg"), quality=80)

if __name__ == "__main__":
    dirs = sorted(d for d in os.listdir(B) if os.path.isdir(os.path.join(B, d)) and any(f.endswith(".mat") for f in os.listdir(os.path.join(B, d))))
    with ProcessPoolExecutor(6) as ex: DATA = [x for x in ex.map(load_donor, dirs)]
    skipped = [d for d, x in zip(dirs, DATA) if x is None]; DATA = [x for x in DATA if x is not None]
    log = open(os.path.join(O, "90_photo_coverage_check.log"), "w")
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
    P(f"donor folders with masks: {len(dirs)} | processed {len(DATA)} | skipped (no two starred photos, missing masks or size mismatch): {skipped}")
    def train():
        X, y, g = [], [], []
        for i, d in enumerate(DATA):
            if not d["donor"].startswith("D"): continue
            for s, S in d["sides"].items():
                idx = np.flatnonzero(S["G"].ravel()); idx = np.random.default_rng(i).choice(idx, min(4000, idx.size), replace=False)
                X.append(feats(S["L"], S["ref"]).reshape(-1, 6)[idx]); y.append(S["T"].ravel()[idx]); g.append(np.full(idx.size, i))
        X = np.vstack(X); y = np.concatenate(y); g = np.concatenate(g); mf = {}
        for tr, te in GroupKFold(11).split(X, y, g):
            m = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.1, random_state=1).fit(X[tr], y[tr])
            for i in np.unique(g[te]): mf[i] = m
        return mf, HistGradientBoostingClassifier(max_iter=150, learning_rate=0.1, random_state=1).fit(X, y), len(y), y.mean()
    def agree(m, S): return float(((m.predict_proba(feats(S["L"], S["ref"])[S["G"]])[:, 1] > 0.5) == S["T"][S["G"]]).mean())
    model_for, full, npx, prev = train(); P(f"training pixels {npx}, of which labelled myocardium {prev:.3f}")
    # pairing re-decided by agreement between colour and masks (model from other donors); then the model is retrained
    changed = []
    for i, d in enumerate(DATA):
        m = model_for.get(i, full); a, b = d["star"]; c = d["cand"]
        if all(k in c for k in (("Anterior", a), ("Posterior", b), ("Anterior", b), ("Posterior", a))):
            p1 = (agree(m, c[("Anterior", a)]) + agree(m, c[("Posterior", b)])) / 2; p2 = (agree(m, c[("Anterior", b)]) + agree(m, c[("Posterior", a)])) / 2
            new = {"Anterior": a, "Posterior": b} if p1 >= p2 else {"Anterior": b, "Posterior": a}; d["pair_margin"] = round(100 * abs(p1 - p2), 1)
            if new != d["pair"]: changed.append(d["donor"]); d["pair"] = new; d["sides"] = {s: c[(s, new[s])] for s in new}
        else: d["pair_margin"] = 99.0     # only one pairing has matching image sizes
    P("pairing changed from the chroma choice to the agreement choice for:", changed)
    model_for, full, npx, prev = train()
    rows = []
    for i, d in enumerate(DATA):
        m = model_for.get(i, full); r = dict(donor=d["donor"], folder=d["folder"], pair_margin=d["pair_margin"], chroma_margin=d["chroma_margin"])
        tot = {}
        for s, S in d["sides"].items():
            G, T = S["G"], S["T"]; F = feats(S["L"], S["ref"])[G]; pr = m.predict_proba(F)[:, 1] > 0.5; lab_t = T[G]; n = G.sum()
            ch = np.hypot(S["L"][..., 1] - S["ref"][1], S["L"][..., 2] - S["ref"][2]); bgl = (ch[G] < 8).mean()
            k = s[:3].lower()
            r.update({k + "_photo": S["photo"], k + "_photo_is_first_starred": S["order"] == 0, k + "_mask_cov": round(100 * (1 - lab_t.mean()), 2), k + "_photo_cov": round(100 * (1 - pr.mean()), 2),
                      k + "_diff": round(100 * (lab_t.mean() - pr.mean()), 2), k + "_pixel_agreement": round(100 * (pr == lab_t).mean(), 1),
                      k + "_myocardium_colour_outside_masks_pct": round(100 * (pr & ~lab_t).sum() / n, 2), k + "_fat_colour_inside_masks_pct": round(100 * (~pr & lab_t).sum() / n, 2),
                      k + "_background_colour_inside_outline_pct": round(100 * bgl, 1), k + "_heart_px": int(n) * K * K})
            tot[k] = (n, lab_t.sum(), pr.sum()); overlay(d["donor"], s, S, pr)
        r["whole_mask_mean"] = round((r["ant_mask_cov"] + r["pos_mask_cov"]) / 2, 2); r["whole_photo_mean"] = round((r["ant_photo_cov"] + r["pos_photo_cov"]) / 2, 2)
        N = tot["ant"][0] + tot["pos"][0]; r["whole_mask_pooled"] = round(100 * (1 - (tot["ant"][1] + tot["pos"][1]) / N), 2); r["whole_photo_pooled"] = round(100 * (1 - (tot["ant"][2] + tot["pos"][2]) / N), 2)
        rows.append(r)
    with open(os.path.join(O, "photo_vs_mask_coverage.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    D = [r for r in rows if r["donor"].startswith("D")]
    for k, nm in (("ant", "anterior"), ("pos", "posterior")):
        a = np.array([r[k + "_mask_cov"] for r in D]); b = np.array([r[k + "_photo_cov"] for r in D]); df = b - a
        P(f"{nm}: n {len(D)} | r(photo, mask) {np.corrcoef(a, b)[0, 1]:.3f} | mean difference photo - mask {df.mean():+.2f} (SD {df.std(ddof=1):.2f}) | median pixel agreement {np.median([r[k + '_pixel_agreement'] for r in D]):.1f} %")
    a = np.array([r["whole_mask_mean"] for r in D]); b = np.array([r["whole_photo_mean"] for r in D]); P(f"whole heart (mean of two sides): r {np.corrcoef(a, b)[0, 1]:.3f} | mean difference {np.mean(b - a):+.2f} (SD {np.std(b - a, ddof=1):.2f})")
    P("\ndonor  pair-margin | ANT mask photo diff agree% | POST mask photo diff agree% | WHOLE mask photo")
    for r in rows:
        P(f"{r['donor']} {r['pair_margin']:6.2f} | {r['ant_mask_cov']:6.2f} {r['ant_photo_cov']:6.2f} {r['ant_diff']:+6.2f} {r['ant_pixel_agreement']:5.1f} | {r['pos_mask_cov']:6.2f} {r['pos_photo_cov']:6.2f} {r['pos_diff']:+6.2f} {r['pos_pixel_agreement']:5.1f} | {r['whole_mask_mean']:6.2f} {r['whole_photo_mean']:6.2f}")
    log.close()
