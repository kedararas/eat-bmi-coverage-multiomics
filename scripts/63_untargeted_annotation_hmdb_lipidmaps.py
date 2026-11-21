"""Step 6a (written before the run): accurate-mass annotation of the epicardial-fat untargeted features against HMDB and LIPID MAPS.

Pre-specification
  Features: all 4,876 EAT features (3,830 positive, 1,046 negative; out/untargeted/EAT_{POS,NEG}_xcms_full.csv, m/z = mzmed).
    Coverage association from out/untargeted/DA_untargeted_EAT_EFC_driftcorrected_masks.csv (drift corrected + quantile normalised; anterior
    coverage, mask-derived). These are the features behind the exploratory metabolome result.
  Databases: HMDB "All Metabolites" structures (data/public/HMDB/structures.zip or .sdf) and LIPID MAPS LMSD (data/public/LIPIDMAPS/LMSD.sdf.zip;
    download date and checksum in README). Monoisotopic neutral mass from the database field (EXACT_MASS or MONO_MASS); if absent,
    computed from the formula. Entries with a net charge in the formula are skipped.
  Matching: |ppm| <= 10 between observed m/z and (neutral mass + adduct shift).
    Positive: [M+H]+, [M+Na]+, [M+NH4]+, [M+K]+, [M+H-H2O]+.  Negative: [M-H]-, [M+HCOO]-, [M+Cl]-, [M-H-H2O]-.
  Confidence: MSI level 3 (putative, accurate mass only, no MS/MS, no retention-time standard). No feature is reported as identified.
  Class question (one, fixed now): are lysophospholipid candidates (LIPID MAPS main classes LMGP0105 monoacylglycerophosphocholines and LMGP0205
    monoacylglycerophosphoethanolamines) more frequent among coverage-associated features than among all features? Fisher exact test, reported as
    descriptive because features are correlated and not independent. All other LIPID MAPS categories and main classes: the same comparison,
    Benjamini-Hochberg across classes, exploratory.
  Outputs (out/annotation/): per-feature table, long candidate table, class summary, log.
"""
import os, re, io, sys, zipfile, collections
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
O = os.path.join(OUT_DIR, "annotation"); os.makedirs(O, exist_ok=True)
UT = os.path.join(OUT_DIR, "untargeted"); IP = GEO_DIR
LOG = open(os.path.join(O, "63_untargeted_annotation.log"), "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n")

PPM = 10.0
ADD = {"POS": [("[M+H]+", 1.007276), ("[M+Na]+", 22.989218), ("[M+NH4]+", 18.033823), ("[M+K]+", 38.963158), ("[M+H-H2O]+", 1.007276 - 18.010565)],
       "NEG": [("[M-H]-", -1.007276), ("[M+HCOO]-", 44.998201), ("[M+Cl]-", 34.969402), ("[M-H-H2O]-", -1.007276 - 18.010565)]}
MONO = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163, "S": 31.97207100, "Cl": 34.96885268, "Br": 78.9183371,
        "F": 18.99840322, "I": 126.904473, "Na": 22.9897692809, "K": 38.96370668, "Se": 79.9165213, "Si": 27.9769265325, "B": 11.0093054, "Fe": 55.9349375,
        "Co": 58.933195, "Mg": 23.9850417, "Ca": 39.96259098, "Zn": 63.9291422, "Cu": 62.9295975, "As": 74.9215965, "Hg": 201.970643, "Mn": 54.9380451}

def formula_mass(f):
    if not f or re.search(r"[+-]$", f): return None
    tot = 0.0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        if el not in MONO: return None
        tot += MONO[el] * (int(n) if n else 1)
    return tot

def read_sdf(text_iter, keep):
    rec, field = {}, None
    for line in text_iter:
        line = line.rstrip("\n")
        if line.startswith("$$$$"):
            yield rec; rec, field = {}, None; continue
        m = re.match(r"^>\s*<([^>]+)>", line)
        if m: field = m.group(1) if m.group(1) in keep else None; continue
        if field and line.strip() and field not in rec: rec[field] = line.strip()

def open_sdf(path_zip_or_sdf):
    if path_zip_or_sdf.endswith(".zip"):
        z = zipfile.ZipFile(path_zip_or_sdf); name = [n for n in z.namelist() if n.lower().endswith(".sdf")][0]
        return io.TextIOWrapper(z.open(name), encoding="utf-8", errors="replace"), name
    return open(path_zip_or_sdf, encoding="utf-8", errors="replace"), os.path.basename(path_zip_or_sdf)

def load_db(label, path, id_f, name_f, extra):
    fh, inner = open_sdf(path); keep = {id_f, name_f, "EXACT_MASS", "MONO_MASS", "MONOISOTOPIC_WEIGHT", "FORMULA", "CHEMICAL_FORMULA"} | set(extra)
    rows, skipped = [], 0
    for r in read_sdf(fh, keep):
        f = r.get("FORMULA") or r.get("CHEMICAL_FORMULA")
        if f and re.search(r"[+-]$", f): skipped += 1; continue
        m = None
        for k in ("EXACT_MASS", "MONO_MASS", "MONOISOTOPIC_WEIGHT"):
            try: m = float(r[k]); break
            except (KeyError, ValueError): pass
        if m is None: m = formula_mass(f)
        if m is None or m <= 0: skipped += 1; continue
        rows.append(dict(db=label, db_id=r.get(id_f, ""), name=r.get(name_f, ""), formula=f or "", neutral_mass=m, **{e.lower(): r.get(e, "") for e in extra}))
    d = pd.DataFrame(rows); P(f"{label}: {len(d)} entries with a usable neutral mass from {os.path.basename(path)} ({inner}); skipped {skipped} (charged or no mass)")
    return d

def find_hmdb():
    for f in ("structures.zip", "structures.sdf"):
        p = os.path.join(IP, "HMDB", f)
        if os.path.exists(p): return p
    sys.exit("HMDB structures file not found in data/public/HMDB/ (structures.zip or structures.sdf)")

LM = load_db("LIPID MAPS", os.path.join(IP, "LIPIDMAPS", "LMSD.sdf.zip"), "LM_ID", "NAME", ["CATEGORY", "MAIN_CLASS", "SUB_CLASS", "ABBREVIATION"])
HM = load_db("HMDB", find_hmdb(), "DATABASE_ID", "GENERIC_NAME", [])
DB = pd.concat([LM, HM], ignore_index=True); DB = DB.sort_values("neutral_mass").reset_index(drop=True); masses = DB.neutral_mass.values

feat = pd.concat([pd.read_csv(os.path.join(UT, f"EAT_{m}_xcms_full.csv"), usecols=["feature", "mzmed", "rtmed"]).assign(mode=m) for m in ("POS", "NEG")], ignore_index=True)
da = pd.read_csv(os.path.join(UT, "DA_untargeted_EAT_EFC_driftcorrected_masks.csv"))[["feature", "logFC", "P.Value", "adj.P.Val"]]
feat = feat.merge(da, on="feature", how="left"); feat["coverage_nominal"] = feat["P.Value"] < 0.05
P(f"features: {len(feat)} ({(feat['mode'] == 'POS').sum()} positive, {(feat['mode'] == 'NEG').sum()} negative); coverage-nominal {int(feat.coverage_nominal.sum())}")

idx_f, idx_d, add_n, ppms = [], [], [], []
for k, r in enumerate(feat.itertuples()):
    for aname, shift in ADD[r.mode]:
        neutral = r.mzmed - shift; tol = neutral * PPM / 1e6
        lo, hi = np.searchsorted(masses, neutral - tol), np.searchsorted(masses, neutral + tol, side="right")
        if hi > lo:
            js = np.arange(lo, hi); idx_f += [k] * len(js); idx_d += list(js); add_n += [aname] * len(js); ppms += list(1e6 * (neutral - masses[js]) / masses[js])
fsel = feat.iloc[idx_f].reset_index(drop=True); dsel = DB.iloc[idx_d].reset_index(drop=True)
L = pd.DataFrame({"feature": fsel.feature, "mode": fsel["mode"], "mzmed": fsel.mzmed, "rtmed": fsel.rtmed, "adduct": add_n, "ppm": np.round(ppms, 2), "db": dsel.db, "db_id": dsel.db_id,
                  "name": dsel["name"], "formula": dsel.formula, "category": dsel.category, "main_class": dsel.main_class, "sub_class": dsel.sub_class, "abbreviation": dsel.abbreviation})
L.to_csv(os.path.join(O, "EAT_untargeted_candidates_long.csv"), index=False)

g = L.groupby("feature")
summ = pd.DataFrame({"n_candidates": g.size(), "n_hmdb": g.apply(lambda d: (d.db == "HMDB").sum()), "n_lipidmaps": g.apply(lambda d: (d.db == "LIPID MAPS").sum()),
                     "best": g.apply(lambda d: "; ".join(f"{x.name} {x.adduct} ({x.ppm:+.1f} ppm, {x.db} {x.db_id})" for x in d.assign(a=d.ppm.abs()).sort_values("a").head(3).itertuples())),
                     "lipidmaps_main_classes": g.apply(lambda d: "; ".join(sorted(set(c for c in d.main_class if isinstance(c, str) and c))))})
F = feat.merge(summ, left_on="feature", right_index=True, how="left").fillna({"n_candidates": 0, "n_hmdb": 0, "n_lipidmaps": 0, "best": "", "lipidmaps_main_classes": ""})
F["msi_level"] = np.where(F.n_candidates > 0, "3 (putative, accurate mass)", "unannotated")
F.sort_values(["coverage_nominal", "P.Value"], ascending=[False, True]).to_csv(os.path.join(O, "EAT_untargeted_annotation_per_feature.csv"), index=False)
for lab, sub in (("all features", F), ("coverage-nominal", F[F.coverage_nominal])):
    P(f"{lab}: {len(sub)}; with any candidate {int((sub.n_candidates > 0).sum())} ({100 * (sub.n_candidates > 0).mean():.0f} %); HMDB {int((sub.n_hmdb > 0).sum())}; LIPID MAPS {int((sub.n_lipidmaps > 0).sum())}; median candidates among annotated {sub.loc[sub.n_candidates > 0, 'n_candidates'].median():.0f}")

def cls_test(col):
    has = L[L.db == "LIPID MAPS"].groupby("feature")[col].apply(lambda s: set(x for x in s if isinstance(x, str) and x))
    allc = sorted(set().union(*has.values)) if len(has) else []; nom = set(F.feature[F.coverage_nominal]); N = len(F); n1 = len(nom); rows = []
    for c in allc:
        fs = set(has.index[has.apply(lambda s: c in s)]); a = len(fs & nom); b = len(fs) - a
        if len(fs) < 10: continue
        orr, p = fisher_exact([[a, n1 - a], [b, (N - n1) - b]])
        rows.append(dict(level=col, cls=c, features_with_class=len(fs), coverage_nominal_with_class=a, share_nominal=round(a / len(fs), 3), share_overall=round(n1 / N, 3), odds_ratio=round(orr, 2), p=p))
    T = pd.DataFrame(rows)
    if len(T): T["fdr"] = multipletests(T.p, method="fdr_bh")[1]
    return T
T = pd.concat([cls_test("category"), cls_test("main_class"), cls_test("sub_class")], ignore_index=True); T.to_csv(os.path.join(O, "EAT_untargeted_class_summary.csv"), index=False)
lyso = T[T.cls.str.contains(r"\[GP0105\]|\[GP0205\]", regex=True)]
P("\n##### pre-specified class question: lysophospholipid candidates (LMGP0105, LMGP0205) among coverage-nominal vs all features (descriptive; features not independent)")
P(lyso.to_string(index=False) if len(lyso) else "  no lysophospholipid sub-class with >= 10 features")
P("\n##### all categories, main classes and sub-classes with >= 10 features (exploratory; BH within the table)")
P(T.sort_values("p").to_string(index=False))
P("DONE"); LOG.close()
