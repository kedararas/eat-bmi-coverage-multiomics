"""Step 3a: parse the core's targeted metabolomics and lipidomics workbooks (data/metabolomics/targeted/).
Checks: 'Data with IDs' vs 'Raw data' (donor <-> injection), pooled-QC CVs, per-sample intensity by injection order. Writes tidy tables to out/targeted/."""
import os, re, sys, glob, csv
import numpy as np, pandas as pd, openpyxl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
O = f"{OUT_DIR}/targeted"; log = open(f"{O}/30_targeted_parse.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
def f2(v):
    try: return float(v)
    except: return np.nan
def sheet_rows(path, name):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sn = next(s for s in wb.sheetnames if s.lower().replace(" ", "") == name.lower().replace(" ", ""))
    return [r for r in wb[sn].iter_rows(values_only=True)], wb.sheetnames
def block(R, key):
    h = next(i for i, r in enumerate(R) if r and str(r[0]).strip() in key)
    cols = [str(c).strip() for c in R[h][1:] if c is not None]; off = 1
    start = h + 1
    if str(R[h + 1][0]).strip().startswith("Randomized"): start = h + 2
    rows = [r for r in R[start:] if r[0] is not None and str(r[0]).strip() != ""]
    d = pd.DataFrame([[f2(v) for v in r[1:1 + len(cols)]] for r in rows], index=[str(r[0]).strip() for r in rows], columns=cols)
    return d, R[:h]
BOOKS = {(layer, tissue): f"{layer}_{tissue}.xlsx" for layer in ("metab", "lipid") for tissue in ("EAT", "myo")}   # core workbooks, see README
def typ(c): return "QC" if re.search(r"pool|qc", c, re.I) else ("NIST" if re.search(r"nist", c, re.I) else ("blank" if re.search(r"blank|solvent", c, re.I) else "sample"))
for (layer, tissue), book in BOOKS.items():
    P(f"\n===== {layer} {tissue}: {os.path.basename(book)}")
    R, names = sheet_rows(f"{TARGETED_DIR}/{book}", "Raw data"); raw, notes = block(R, ("Metabolites", "Lipids", "Lipid", "Metabolite"))
    R2, _ = sheet_rows(f"{TARGETED_DIR}/{book}", "Data with IDs"); dat, _ = block(R2, ("Original ID", "Original"))
    P("sheets:", names); P("core notes:", " | ".join(str(r[0]) for r in notes if r and r[0])[:900])
    P("Raw sheet:", raw.shape, "| Data with IDs:", dat.shape, "| duplicate feature names in raw:", int(raw.index.duplicated().sum()), "| in Data with IDs:", int(dat.index.duplicated().sum()))
    P("same feature names and order in both sheets:", list(raw.index) == list(dat.index))
    types = pd.Series({c: typ(c) for c in raw.columns}); P("injections by type:", types.value_counts().to_dict())
    # donor ↔ injection by exact value identity
    mp = {}
    for d in dat.columns:
        hit = [c for c in raw.columns if types[c] == "sample" and np.allclose(raw[c].values, dat[d].values, equal_nan=True)]
        mp[d] = hit
    P("donor columns matched to exactly one sample injection:", sum(len(v) == 1 for v in mp.values()), "of", dat.shape[1], "| ambiguous or unmatched:", {d: v for d, v in mp.items() if len(v) != 1})
    inj = pd.DataFrame({"acq": raw.columns, "type": types.values}); inj["order"] = range(1, len(inj) + 1)
    inv = {v[0]: d for d, v in mp.items() if len(v) == 1}; inj["sample"] = inj.acq.map(inv)
    inj["median"] = raw.median().values; inj["n_missing"] = raw.isna().sum().values
    # QC CV
    qc = raw.loc[:, types[types == "QC"].index]; cv = qc.std(ddof=1, axis=1) / qc.mean(axis=1)
    P("pooled QC injections:", qc.shape[1], "| per-feature mean of QC: min %.3f median %.3f max %.3f" % (qc.mean(axis=1).min(), qc.mean(axis=1).median(), qc.mean(axis=1).max()),
      "| QC CV: median %.3f, max %.3f, features with CV > 0.20: %d" % (cv.median(), cv.max(), int((cv > 0.20).sum())))
    P("non-positive or missing values in donor columns:", int((dat <= 0).sum().sum()), "/", int(dat.isna().sum().sum()))
    inj.to_csv(f"{O}/{layer}_{tissue}_injections.csv", index=False); dat.to_csv(f"{O}/{layer}_{tissue}_data_with_ids.csv"); raw.to_csv(f"{O}/{layer}_{tissue}_raw_sheet.csv")
    s = inj[inj.type == "sample"]; P("sample medians: min %.3f median %.3f max %.3f | lowest 9:" % (s["median"].min(), s["median"].median(), s["median"].max()),
                                    [(r.sample, r.order, round(r["median"], 3)) for _, r in s.sort_values("median").head(9).iterrows()])
