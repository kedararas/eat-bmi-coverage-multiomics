"""Step 6b (written before the MSE files were available): class-diagnostic fragments for the lysophospholipid-candidate features.

Data: the two MSE ("MSECONTINUUM") runs per ion mode of the epicardial-fat batch (runs 60 and 61, injected after the pooled QCs), converted with
ProteoWizard msconvert (vendor peak picking, lock-mass scans removed) to mzML; expected in data/metabolomics/untargeted/mse_mzml/ as
*adipose*_POS_*.mzML and *adipose*_NEG_*.mzML. In MSE, function 1 is low collision
energy (precursors) and function 2 high energy (fragments of everything co-eluting), so a fragment counts only if it co-elutes with the precursor.

Pre-specification
  Features: the 88 EAT features with an LPC [GP0105] or LPE [GP0205] candidate (script 63). Scored only where the best LPC/LPE candidate adduct has a defined
    diagnostic (below); others are listed as "not scored".
  Diagnostics (all at 10 ppm):
    positive [M+H]+ or [M+H-H2O]+, LPC candidate: fragment m/z 184.0733 (phosphocholine)
    positive [M+H]+, LPE candidate: fragment at precursor m/z - 141.0191 (neutral loss of phosphoethanolamine)
    negative [M-H]-, LPE candidate: fragment m/z 196.0380 or 140.0118 (glycerophosphoethanolamine head-group ions)
    negative [M+HCOO]-, LPC candidate: fragment at precursor m/z - 60.0211 ([M-CH3]-, loss of methyl formate)
  Co-elution: within feature RT +/- 0.15 min, extracted-ion chromatograms of the precursor (function 1, 10 ppm) and the diagnostic (function 2) must both
    have a maximum above zero, apexes within 0.05 min, and Pearson r >= 0.8 across the scans of the window. A feature is "confirmed at class level" if this
    holds in at least one of the two MSE runs.
  Control: the same diagnostics applied to every non-LPC/LPE feature of the same ion mode eluting in the LPC/LPE window (5.8 to 7.5 min), using the
    positive-mode LPC rule (184.0733) and the negative-mode LPE rule (196.0380/140.0118) - the base rate at which the diagnostic co-elutes by chance.
  Reporting: confirmed / not confirmed / precursor absent / not scored, per feature; counts for LPC/LPE features against the control base rate.
    A confirmed feature is reported as MSI level 2 for the lipid class (head group confirmed), not for the exact species (acyl chain not confirmed).
"""
import os, re, sys, glob, base64, zlib
import numpy as np, pandas as pd
from lxml import etree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
MZDIR = os.path.join(UNTARGETED_DIR, "mse_mzml"); O = os.path.join(OUT_DIR, "annotation"); LOG = open(os.path.join(O, "65_mse_lysophospholipid_fragments.log"), "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n")
PPM, WIN, APEX, RMIN = 10.0, 0.15, 0.05, 0.8
NS = "{http://psi.hupo.org/ms/mzml}"

def read_mzml(path):
    """Return {function: (rt array in min, list of (mz, intensity) arrays)} for function 1 and 2."""
    out = {1: ([], []), 2: ([], [])}
    for _, sp in etree.iterparse(path, tag=NS + "spectrum", huge_tree=True):
        sid = sp.get("id", ""); m = re.search(r"function=(\d+)", sid); fn = int(m.group(1)) if m else None
        if fn not in out: sp.clear(); continue
        rt = None
        for cv in sp.iter(NS + "cvParam"):
            if cv.get("accession") == "MS:1000016":
                rt = float(cv.get("value")); rt = rt / 60 if cv.get("unitName", "minute") == "second" else rt
        arrs = {}
        for bda in sp.iter(NS + "binaryDataArray"):
            acc = {cv.get("accession") for cv in bda.iter(NS + "cvParam")}
            raw = base64.b64decode(bda.find(NS + "binary").text or b"")
            if "MS:1000574" in acc: raw = zlib.decompress(raw)
            a = np.frombuffer(raw, dtype=np.float64 if "MS:1000523" in acc else np.float32)
            arrs["mz" if "MS:1000514" in acc else "i" if "MS:1000515" in acc else "x"] = a
        if rt is not None and "mz" in arrs: out[fn][0].append(rt); out[fn][1].append((arrs["mz"].astype(float), arrs["i"].astype(float)))
        sp.clear()
    return {k: (np.array(v[0]), v[1]) for k, v in out.items()}

def xic(run, fn, mz, lo, hi):
    rts, sp = run[fn]; k = np.where((rts >= lo) & (rts <= hi))[0]; tol = mz * PPM / 1e6; y = []
    for j in k:
        m, i = sp[j]; sel = np.abs(m - mz) <= tol; y.append(i[sel].sum() if sel.any() else 0.0)
    return rts[k], np.array(y)

def coelute(run, prec_mz, frag_mzs, rt):
    t1, y1 = xic(run, 1, prec_mz, rt - WIN, rt + WIN)
    if len(y1) < 4 or y1.max() <= 0: return "precursor absent", None
    best = None
    for fm in frag_mzs:
        t2, y2 = xic(run, 2, fm, rt - WIN, rt + WIN)
        if len(y2) < 4 or y2.max() <= 0: continue
        yi = np.interp(t2, t1, y1); r = np.corrcoef(yi, y2)[0, 1] if yi.std() > 0 and y2.std() > 0 else 0.0
        ok = abs(t1[y1.argmax()] - t2[y2.argmax()]) <= APEX and r >= RMIN
        if best is None or r > best[1]: best = (fm, r, ok)
    if best is None: return "fragment absent", None
    return ("confirmed" if best[2] else "not co-eluting"), round(best[1], 2)

def diagnostics(mode, adduct, cls, mz):
    if mode == "POS" and cls == "LPC" and adduct in ("[M+H]+", "[M+H-H2O]+"): return [184.0733]
    if mode == "POS" and cls == "LPE" and adduct == "[M+H]+": return [mz - 141.0191]
    if mode == "NEG" and cls == "LPE" and adduct == "[M-H]-": return [196.0380, 140.0118]
    if mode == "NEG" and cls == "LPC" and adduct == "[M+HCOO]-": return [mz - 60.0211]
    return None

files = sorted(glob.glob(os.path.join(MZDIR, "*adipose*.mzML")))
if not files: sys.exit(f"no adipose MSE mzML files in {MZDIR}")
runs = {}
for f in files:
    mode = "POS" if "_POS_" in os.path.basename(f) else "NEG"; runs.setdefault(mode, []).append(read_mzml(f))
    r = runs[mode][-1]; P(f"{os.path.basename(f)}: function 1 {len(r[1][0])} scans, function 2 {len(r[2][0])} scans, RT {r[1][0].min():.2f} to {r[1][0].max():.2f} min")

L = pd.read_csv(os.path.join(O, "EAT_untargeted_candidates_long.csv"), low_memory=False); F = pd.read_csv(os.path.join(O, "EAT_untargeted_annotation_per_feature.csv"))
ly = L[L.sub_class.astype(str).str.contains("GP0105|GP0205")].copy(); ly["cls"] = np.where(ly.sub_class.str.contains("GP0105"), "LPC", "LPE")
best = ly.assign(a=ly.ppm.abs()).sort_values("a").groupby("feature").first().reset_index()
rows = []
for b in best.itertuples():
    f = F[F.feature == b.feature].iloc[0]; dg = diagnostics(b.mode, b.adduct, b.cls, b.mzmed)
    if dg is None or b.mode not in runs: rows.append(dict(feature=b.feature, mode=b.mode, rt=b.rtmed, best=b.abbreviation, adduct=b.adduct, cls=b.cls, coverage_nominal=f.coverage_nominal, logFC=f.logFC, result="not scored", r=None)); continue
    res = [coelute(run, b.mzmed, dg, b.rtmed) for run in runs[b.mode]]
    final = "confirmed" if any(x[0] == "confirmed" for x in res) else res[0][0] if all(x[0] == res[0][0] for x in res) else "not co-eluting"
    rows.append(dict(feature=b.feature, mode=b.mode, rt=b.rtmed, best=b.abbreviation, adduct=b.adduct, cls=b.cls, coverage_nominal=f.coverage_nominal, logFC=f.logFC, result=final, r=max([x[1] for x in res if x[1] is not None], default=None)))
R = pd.DataFrame(rows); R.to_csv(os.path.join(O, "EAT_lysophospholipid_MSE_check.csv"), index=False)
P("\n##### LPC/LPE-candidate features (best candidate)"); P(pd.crosstab(R.result, R.coverage_nominal, margins=True).to_string())
P(pd.crosstab([R["mode"], R.cls], R.result).to_string())

ctl = F[(~F.feature.isin(ly.feature)) & (F.rtmed.between(5.8, 7.5))]; cr = []
for c in ctl.itertuples():
    if c.mode not in runs: continue
    dg = [184.0733] if c.mode == "POS" else [196.0380, 140.0118]; res = [coelute(run, c.mzmed, dg, c.rtmed) for run in runs[c.mode]]
    cr.append(dict(feature=c.feature, mode=c.mode, result="confirmed" if any(x[0] == "confirmed" for x in res) else res[0][0]))
C = pd.DataFrame(cr); C.to_csv(os.path.join(O, "EAT_lysophospholipid_MSE_control.csv"), index=False)
P("\n##### control: non-LPC/LPE features in 5.8 to 7.5 min, same diagnostics (base rate of chance co-elution)"); P(pd.crosstab(C["mode"], C.result).to_string())
sc = R[R.result != "not scored"]
P(f"\nconfirmed: LPC/LPE features {int((sc.result == 'confirmed').sum())} of {len(sc)} scored ({100 * (sc.result == 'confirmed').mean():.0f} %) vs control {int((C.result == 'confirmed').sum())} of {len(C)} ({100 * (C.result == 'confirmed').mean():.0f} %)")
P("DONE"); LOG.close()
