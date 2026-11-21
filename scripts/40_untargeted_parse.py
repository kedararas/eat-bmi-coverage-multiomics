"""Step 4a: untargeted LC-MS feature tables. Rebuild the run -> sample -> donor map from the run annotation sheets and the randomisation list,
and characterise the XCMS diffreport ordering (sorted by a t-test of early against late runs). Inputs in data/metabolomics/untargeted/ (see README).
Outputs: out/untargeted/<tissue>_<mode>_xcms_full.csv (features x runs, with drift p and diffreport rank) and <tissue>_<mode>_runs.csv (run map)."""
import os, re, sys, csv
import numpy as np, pandas as pd, openpyxl
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
U = UNTARGETED_DIR; O = f"{OUT_DIR}/untargeted"; log = open(f"{O}/40_untargeted_parse.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
md = pd.read_csv(f"{OUT_DIR}/donor_metadata.csv", index_col=0)
# randomisation list: sample number -> donor sample, per tissue
ws = openpyxl.load_workbook(f"{U}/randomised_sample_list.xlsx", read_only=True, data_only=True)["Randomized Sample List"]
R = [r for r in ws.iter_rows(values_only=True) if any(v is not None for v in r)]; h = [str(x).strip() if x is not None else "" for x in R[0]]
iO, iT, iS = h.index("Randomized Order"), h.index("Tissue Type"), h.index("SampleID")      # header repeats 'SampleID'; use the first occurrence
rand = {(str(r[iT]).strip(), int(r[iO])): str(r[iS]).strip() for r in R[1:]}
iF = h.index("File Name") if "File Name" in h else None
listfile = {str(r[iS]).strip(): str(r[iF]).strip() for r in R[1:] if iF is not None and r[iF]}
P("randomisation list rows:", len(R) - 1, "| per tissue:", {t: sum(1 for k in rand if k[0] == t) for t in ("A", "M")}, "| rows carrying a file name:", len(listfile))
# per tissue and ion mode: full XCMS feature table, XCMS diffreport (same features, sorted by run-order p-value), tissue code in the randomisation list
CFG = {(t, m): (f"xcms_{t}_{m}.csv", f"diffreport_{t}_{m}.tsv", tl) for t, tl in (("EAT", "A"), ("myo", "M")) for m in ("POS", "NEG")}
ann = {}
for t in ("EAT", "myo"):
    w = openpyxl.load_workbook(f"{U}/run_annotation_{t}.xlsx", read_only=True, data_only=True).worksheets[0]
    for r in list(w.iter_rows(values_only=True))[1:]:
        if r[0]: ann[str(r[0]).strip()] = (str(r[1]).strip(), str(r[2]).strip())
P("run annotation rows:", len(ann))
for (tissue, mode), (full, diff, tl) in CFG.items():
    P(f"\n===== {tissue} {mode}")
    X = pd.read_csv(f"{U}/{full}"); runs = [c for c in X.columns if c not in ("mzmed", "rtmed")]
    info = pd.DataFrame({"col": runs}); info["run"] = info.col.str.replace(r"01$", "", regex=True); info["idx"] = info.run.str.extract(r"_(\d+)$")[0].astype(int)
    info["sample_id"] = info.run.map(lambda r: ann.get(r, ("?", "?"))[0]); info["acq"] = info.run.map(lambda r: ann.get(r, ("?", "?"))[1])
    info["type"] = info.sample_id.map(lambda s: "sample" if s.isdigit() else s); info["donor_sample"] = [rand.get((tl, int(s))) if s.isdigit() else None for s in info.sample_id]
    P("runs in XCMS table:", len(runs), "| indices", info.idx.min(), "to", info.idx.max(), "| by type:", info.type.value_counts().to_dict(), "| acquisition modes:", info.acq.unique().tolist())
    P("QC run indices:", info.idx[info.type == "QC"].tolist(), "| donors mapped:", info.donor_sample.notna().sum(), "| unique:", info.donor_sample.dropna().nunique())
    X["name"] = ["M%dT%d" % (round(m), round(t * 60)) for m, t in zip(X.mzmed, X.rtmed)]
    P("features:", len(X), "| duplicate integer labels M..T..:", int(X.name.duplicated().sum()), "| zero intensities among sample runs:", int((X[info.col[info.type == "sample"]] == 0).sum().sum()), "| NaN:", int(X[runs].isna().sum().sum()))
    # XCMS diffreport
    Dr = pd.read_csv(f"{U}/{diff}", sep="\t", index_col=0)
    P("XCMS diffreport rows:", len(Dr), "| group sizes:", Dr.group1.max(), Dr.group2.max(), "| sorted by ascending p-value:", bool((np.diff(Dr.pvalue.values) >= -1e-300).all()),
      "| intensities identical to the XCMS csv (row order kept):", bool(np.allclose(Dr[runs].values, X[runs].values, rtol=1e-9)) if len(Dr) == len(X) else "row count differs")
    g1 = info.col[info.idx <= 31]; g2 = info.col[info.idx >= 32]
    t, p = stats.ttest_ind(X[g1].values[:50], X[g2].values[:50], axis=1, equal_var=False)
    P("diffreport t-statistic reproduced by Welch test of run indices <=31 vs >=32 (first 50 features): max |difference| %.3g" % np.max(np.abs(np.abs(t) - np.abs(Dr.tstat.values[:50]))))
    # run half vs BMI
    s = info[info.type == "sample"].copy(); s["bmi"] = [md.bmi[x[:-1]] for x in s.donor_sample]; s["efc"] = [md.efc_ant[x[:-1]] for x in s.donor_sample]
    a, b = s.bmi[s.idx <= 31], s.bmi[s.idx >= 32]
    P("BMI by run half: first %.1f (n %d) vs second %.1f (n %d), Welch p %.3f | BMI vs run index r %.2f | anterior coverage vs run index r %.2f" % (a.mean(), len(a), b.mean(), len(b), stats.ttest_ind(a, b, equal_var=False)[1], stats.pearsonr(s.bmi, s.idx)[0], s[["efc", "idx"]].dropna().corr().iloc[0, 1]))
    qc = X[info.col[info.type == "QC"]]; cv = qc.std(ddof=1, axis=1) / qc.mean(axis=1)
    P("pooled QC CV across %d QC runs: median %.3f; share of features with CV < 0.30: %.2f" % (qc.shape[1], cv.median(), (cv < 0.30).mean()))
    X.insert(0, "feature", [f"{mode}_{m:.4f}_{t:.2f}" for m, t in zip(X.mzmed, X.rtmed)]); X["drift_p"] = Dr.pvalue.values if len(Dr) == len(X) else np.nan; X["rank_in_diffreport"] = range(1, len(X) + 1)
    X.to_csv(f"{O}/{tissue}_{mode}_xcms_full.csv", index=False); info.to_csv(f"{O}/{tissue}_{mode}_runs.csv", index=False)
