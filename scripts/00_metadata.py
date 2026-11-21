"""Step 0: donor metadata from the donor workbook, coding rules, cohort sets, confounder screen.
Source: the donor workbook (data/metadata/donor_information.xlsx), sheet 'Original - Table 1'.
Cohort sets are taken from the data files themselves: RNA-seq donors from the STAR count tables, metabolite donors from the core's targeted workbooks.
Output: out/donor_metadata.csv."""
import os, re, sys, glob, csv
import numpy as np, pandas as pd, openpyxl
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
log = open(f"{OUT_DIR}/00_metadata.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
def sheet(path, name):
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True)[name]; R = list(ws.iter_rows(values_only=True))
    h = next(i for i, r in enumerate(R) if r and str(r[0]).strip().upper() == "DONOR ID"); H = [str(x).strip() if x is not None else f"col{j}" for j, x in enumerate(R[h])]
    return pd.DataFrame([r for r in R[h + 1:] if r[0] and re.match(r"D\d+", str(r[0]))], columns=H).set_index("DONOR ID")
k = sheet(DONOR_XLSX, "Original - Table 1")
P("donor workbook donors:", len(k), "| columns:", list(k.columns))

def binary(v):
    """1 = condition recorded; 0 = recorded absent; NaN = blank / NA. Returns (value, flag)."""
    if v is None or (isinstance(v, float) and np.isnan(v)): return np.nan, "blank"
    s = str(v).strip(); u = s.upper()
    if u in ("", "NA", "N/A", "NONE", "UNKNOWN"): return np.nan, "NA"
    if "FAMILY" in u: return 0.0, "family history only (source: %s)" % s
    if u.startswith("Y"): return 1.0, "" if u == "Y" else "qualified yes (source: %s)" % s
    if u.startswith("N"): return 0.0, "" if u == "N" else "qualified no (source: %s)" % s
    return np.nan, "unparsed: " + s
m = pd.DataFrame(index=k.index)
m["age"] = pd.to_numeric(k["AGE"], errors="coerce"); m["sex"] = k["SEX"].astype(str).str.strip().str.title()
m["bmi"] = pd.to_numeric(k["BMI"], errors="coerce")
for c, n in (("EAT COVERAGE ANTERIOR", "efc_ant"), ("EAT COVERAGE POSTERIOR", "efc_post"), ("EAT COVERAGE AVERAGE", "efc_avg")): m[n] = pd.to_numeric(k[c], errors="coerce")
flags = []
for c, n in (("DIABETES", "diabetes"), ("HIGH BLOOD PRESSURE", "htn"), ("CAD", "cad"), ("SMOKER", "smoker"), ("ALCOHOL", "alcohol"), ("DRUGS", "drugs")):
    r = [binary(v) for v in k[c]]; m[n] = [x[0] for x in r]
    flags += [(d, n, f) for d, (x, f) in zip(k.index, r) if f]
m["cod"] = k["CAUSE OF DEATH"].astype(str).str.strip(); m["lvef"] = pd.to_numeric(k["LVEF"].astype(str).str.replace("%", ""), errors="coerce")
m.loc[m.lvef > 1.5, "lvef"] /= 100
P("coding flags (non-plain entries):"); [P("   ", f) for f in flags]

# cohort sets from the data files themselves
rna = sorted({re.search(r"-(D\d+)[AM]-", os.path.basename(t)).group(1) for t in glob.glob(f"{STAR_COUNTS}/*_ReadsPerGene.out.tab") if re.search(r"-(D\d+)[AM]-", os.path.basename(t))})
def workbook_samples(path):
    """donor sample columns (e.g. D01A) of the core workbook's 'Data with IDs' sheet"""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True); sn = next(s for s in wb.sheetnames if s.lower().replace(" ", "") == "datawithids")
    for r in wb[sn].iter_rows(values_only=True):
        if r and str(r[0]).strip() in ("Original ID", "Original"): return [str(c).strip() for c in r[1:] if c is not None]
sets = {"rna": rna}
for name, f in (("metab_EAT", "metab_EAT.xlsx"), ("metab_myo", "metab_myo.xlsx"), ("lipid_EAT", "lipid_EAT.xlsx"), ("lipid_myo", "lipid_myo.xlsx")):
    sets[name] = sorted({s[:-1] for s in workbook_samples(f"{TARGETED_DIR}/{f}")})
for n, s in sets.items(): P(f"donors in {n}: {len(s)} | missing from metadata: {sorted(set(s) - set(m.index))}")
met = sets["metab_EAT"]; P("all four metabolomics/lipidomics donor sets identical:", all(sets[x] == met for x in sets if x != "rna"))
P("RNA ∩ metabolomics donors:", len(set(rna) & set(met)), "| RNA only:", sorted(set(rna) - set(met)), "| metabolomics only:", sorted(set(met) - set(rna)), "| metadata only:", sorted(set(m.index) - set(rna) - set(met)))
m["in_rna"] = m.index.isin(rna); m["in_metab"] = m.index.isin(met)
m.to_csv(f"{OUT_DIR}/donor_metadata.csv")

def screen(d, label):
    P(f"-- confounder screen, {label} (n = {len(d)}); BMI range {d.bmi.min()}-{d.bmi.max()}, mean {d.bmi.mean():.1f}")
    for c in ("age", "efc_ant", "efc_post", "efc_avg", "lvef"):
        x = d[["bmi", c]].dropna(); r, p = stats.pearsonr(x.bmi, x[c]); P(f"   BMI vs {c:9s} r {r:+.2f} p {p:.3f} n {len(x)}")
    x = d.dropna(subset=["bmi"]); t, p = stats.ttest_ind(x.bmi[x.sex == "Female"], x.bmi[x.sex == "Male"], equal_var=False)
    P(f"   BMI by sex: F {x.bmi[x.sex=='Female'].mean():.1f} (n {sum(x.sex=='Female')}) vs M {x.bmi[x.sex=='Male'].mean():.1f} (n {sum(x.sex=='Male')}) p {p:.3f}")
    for c in ("diabetes", "htn", "cad", "smoker"):
        x = d[["bmi", c]].dropna(); a, b = x.bmi[x[c] == 0], x.bmi[x[c] == 1]; t, p = stats.ttest_ind(a, b, equal_var=False)
        P(f"   BMI by {c:8s}: no {a.mean():.1f} (n {len(a)}) vs yes {b.mean():.1f} (n {len(b)}) Welch p {p:.3f} | missing {d[c].isna().sum()}")
screen(m, "all metadata donors"); screen(m[m.in_rna], "RNA-seq donors"); screen(m[m.in_metab], "metabolomics donors")

