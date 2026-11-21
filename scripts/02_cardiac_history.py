"""Step 0b: recorded cardiac history per donor and the structural-heart-disease flag used by the sensitivity analyses (scripts 64, 66, 96) and Table S1.
Source: donor workbook, sheets 'Original - Table 1' (primary) and 'Vein Diagram - Table 1' (shown for comparison only).
Rule, fixed before the sensitivity analyses were run: structural heart disease = recorded myocardial infarction or ischaemic disease, heart failure or
cardiomyopathy, or left-ventricular ejection fraction below 0.40 (all from the 'Original' sheet).
Output: out/cardiac_history.csv."""
import os, re, sys, numpy as np, pandas as pd, openpyxl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
wb = openpyxl.load_workbook(DONOR_XLSX, read_only=True, data_only=True)
def sheet(name):
    R = list(wb[name].iter_rows(values_only=True)); h = next(i for i, r in enumerate(R) if r and str(r[0]).strip().upper() == "DONOR ID")
    H = [str(x).strip() if x is not None else f"col{j}" for j, x in enumerate(R[h])]
    return pd.DataFrame([r for r in R[h + 1:] if r[0] and re.match(r"D\d+", str(r[0]))], columns=H).set_index("DONOR ID")
o = sheet("Original - Table 1"); v = sheet("Vein Diagram - Table 1")
md = pd.read_csv(os.path.join(OUT_DIR, "donor_metadata.csv"), index_col=0)
def txt(x): return "" if x is None else str(x).strip()
def ef(x):
    s = txt(x).replace("%", "")
    try: f = float(s)
    except ValueError: return np.nan
    return f / 100 if f > 1.5 else f
rows = []
for d in md.index:
    ho, lo = txt(o.loc[d, "HEART DISEASE"]), o.loc[d, "LVEF"]
    hv, lv = (txt(v.loc[d, "HEART DISEASE"]), v.loc[d, "LVEF"]) if d in v.index else ("", None)
    e = ef(lo); why = []
    if re.search(r"\bMI\b|ischemi|ischaemi|infarct", ho, re.I): why.append("MI / ischaemic disease")
    if re.search(r"\bCHF\b|heart failure|cardiomyopathy", ho, re.I): why.append("heart failure / cardiomyopathy")
    if not np.isnan(e) and e < 0.40: why.append("LVEF below 0.40")
    rows.append(dict(donor=d, heart_disease_original=ho, lvef_original=txt(lo), heart_disease_vein=hv, lvef_vein=txt(lv), lvef=e,
                     structural_disease="yes" if why else "no", reason="; ".join(why),
                     transcriptome_39="yes" if (bool(md.loc[d, "in_rna"]) and d != "D55") else "no", metabolite_47="yes" if bool(md.loc[d, "in_metab"]) else "no"))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT_DIR, "cardiac_history.csv"), index=False, lineterminator="\r\n")
print("structural heart disease:", ", ".join(T.donor[T.structural_disease == "yes"]))
print("  transcriptome set:", ", ".join(T.donor[(T.structural_disease == "yes") & (T.transcriptome_39 == "yes")]), "| metabolite set:", ", ".join(T.donor[(T.structural_disease == "yes") & (T.metabolite_47 == "yes")]))
