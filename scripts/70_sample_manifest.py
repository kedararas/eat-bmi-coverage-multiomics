"""Step 7: sample manifest, one row per donor and one per sample, with the analysis sets each donor belongs to.
Built from: donor workbook (covariates), STAR tables and logs (RNA-seq), core workbooks (targeted), XCMS run tables (untargeted), GEO record (accessions, RIN).
Colour code: green = use, red = failed / exclude, amber = usable with a caution, grey = no data. Output: out/sample_manifest.xlsx (read by 70b and 95)."""
import os, re, sys
import numpy as np, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
from openpyxl.utils import get_column_letter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
import openpyxl
md = pd.read_csv(f"{OUT_DIR}/donor_metadata.csv", index_col=0)
ws0 = openpyxl.load_workbook(DONOR_XLSX, read_only=True, data_only=True)["Original - Table 1"]; R = list(ws0.iter_rows(values_only=True)); H = [str(x).strip() if x is not None else "" for x in R[1]]
k = pd.DataFrame([r for r in R[2:] if r[0]], columns=H).set_index("DONOR ID")
qc = pd.read_csv(f"{OUT_DIR}/rna_library_qc.csv", index_col=0); geo = pd.read_csv(f"{OUT_DIR}/public/GSE334029_sample_characteristics.csv").set_index("library")
inj = {(l, t): pd.read_csv(f"{OUT_DIR}/targeted/{l}_{t}_injections.csv").dropna(subset=["sample"]).set_index("sample") for l in ("metab", "lipid") for t in ("EAT", "myo")}
runs = {t: pd.read_csv(f"{OUT_DIR}/untargeted/{t}_POS_runs.csv").dropna(subset=["donor_sample"]).set_index("donor_sample") for t in ("EAT", "myo")}
FAILED_METAB = ["D52", "D15", "D47", "D21", "D31", "D35", "D33", "D10"]; FAILED_RNA = {"D55M": "failed ribo-depletion: 14.3 % unique mapping, 19 M counted reads"}
G, Rd, Am, Gy, Hd = (PatternFill("solid", fgColor=c) for c in ("C6EFCE", "FFC7CE", "FFEB9C", "E7E6E6", "1F4E78"))
def bmi_class(b): return "" if pd.isna(b) else ("underweight (<18.5)" if b < 18.5 else "normal (18.5-24.9)" if b < 25 else "overweight (25-29.9)" if b < 30 else "obese (>=30)")
def yn(v): return "missing" if pd.isna(v) else ("yes" if v == 1 else "no")
rows = []; fills = []
for d in md.index:
    m = md.loc[d]; src = k.loc[d]; rna = bool(m.in_rna); met = bool(m.in_metab); r = {}; f = {}
    r["Donor"] = d; r["Age"] = int(m.age); r["Sex"] = m.sex; r["Race"] = src["RACE"] if src["RACE"] else ""; r["BMI"] = m.bmi; r["BMI class"] = bmi_class(m.bmi)
    r["Coverage anterior %"] = m.efc_ant; r["Coverage posterior %"] = m.efc_post; r["Coverage average %"] = m.efc_avg
    r["Diabetes"] = yn(m.diabetes); r["Hypertension"] = yn(m.htn)
    cad_src = "" if src["CAD"] is None else str(src["CAD"]).strip(); cad_lab = 1.0 if d in ("D30", "D57") else m.cad      # "Y* (family)" = donor had CAD, and family history was noted as additional information
    fam = "yes" if "family" in cad_src.lower() else ("missing" if pd.isna(m.cad) and cad_src.upper() in ("", "NA", "N/A", "NONE") else "no")
    r["CAD (source entry)"] = cad_src; r["CAD (coded)"] = yn(cad_lab); r["CAD family history noted"] = fam; r["Smoker"] = yn(m.smoker); r["Cause of death"] = m.cod if m.cod != "None" else ""; r["LVEF"] = m.lvef
    if "family" in cad_src.lower() or "mild" in cad_src.lower(): f["CAD (source entry)"] = Am
    # RNA-seq
    r["RNA-seq EAT library"] = "yes" if rna else "no"; f["RNA-seq EAT library"] = G if rna else Gy
    if not rna: r["RNA-seq myocardium library"] = "no"; f["RNA-seq myocardium library"] = Gy
    elif d + "M" in FAILED_RNA: r["RNA-seq myocardium library"] = "FAILED QC"; f["RNA-seq myocardium library"] = Rd
    else: r["RNA-seq myocardium library"] = "yes"; f["RNA-seq myocardium library"] = G
    use_rna = rna and d != "D55"
    r["USE: transcriptome (QC-pass pairs)"] = "yes" if use_rna else ("no - failed myocardial library" if d == "D55" else "no"); f["USE: transcriptome (QC-pass pairs)"] = G if use_rna else (Rd if d == "D55" else Gy)
    hc = use_rna and not pd.isna(m.htn) and not pd.isna(cad_lab); r["USE: transcriptome, hypertension/CAD-adjusted"] = "yes" if hc else ("no - comorbidity missing" if use_rna else "no"); f["USE: transcriptome, hypertension/CAD-adjusted"] = G if hc else (Am if use_rna else Gy)
    ce = use_rna and not pd.isna(m.efc_ant); r["USE: transcriptome, coverage models"] = "yes" if ce else ("no - coverage missing" if use_rna else "no"); f["USE: transcriptome, coverage models"] = G if ce else (Am if use_rna else Gy)
    # metabolomics / lipidomics
    r["USE: targeted metabolomics EAT"] = "yes" if met else "no"; f["USE: targeted metabolomics EAT"] = G if met else Gy
    if not met: r["USE: targeted metabolomics myocardium"] = "no"; f["USE: targeted metabolomics myocardium"] = Gy
    elif d in FAILED_METAB: r["USE: targeted metabolomics myocardium"] = "no - FAILED injection"; f["USE: targeted metabolomics myocardium"] = Rd
    else: r["USE: targeted metabolomics myocardium"] = "yes"; f["USE: targeted metabolomics myocardium"] = G
    for c in ("USE: lipidomics EAT", "USE: lipidomics myocardium", "USE: untargeted EAT", "USE: untargeted myocardium"): r[c] = "yes" if met else "no"; f[c] = G if met else Gy
    cm = met and not pd.isna(m.efc_ant); r["USE: metabolomics/lipidomics coverage models"] = "yes" if cm else ("no - coverage missing" if met else "no"); f["USE: metabolomics/lipidomics coverage models"] = G if cm else (Am if met else Gy)
    both = rna and met; r["In both RNA-seq and metabolomics sets"] = "yes" if both else "no"; f["In both RNA-seq and metabolomics sets"] = G if both else Gy
    notes = []
    if d == "D55": notes.append("myocardial RNA library failed ribo-depletion; EAT library is valid; no coverage measurement")
    if d in FAILED_METAB: notes.append("myocardial targeted-metabolomics injection failed (86-312x below the others, profile uncorrelated); lipidomics and untargeted runs of this donor are normal")
    if "family" in cad_src.lower() and cad_src.upper().startswith("Y"): notes.append("CAD entry 'Y* (family)': donor had CAD; family history noted as additional information")
    if m.bmi < 18.5: notes.append("underweight")
    if not rna and not met: notes.append("metadata only, no omics")
    r["Notes"] = "; ".join(notes); rows.append(r); fills.append(f)
D = pd.DataFrame(rows)
# per-sample sheet
S = []
for d in md.index:
    for t, tl, tn in (("A", "EAT", "epicardial adipose tissue"), ("M", "myo", "LV myocardium")):
        s = d + t; r = {"Sample": s, "Donor": d, "Tissue": tn}
        if s in qc.index:
            r.update({"RNA library": qc.loc[s, "library"], "GEO sample": geo.loc[s, "gsm"] if s in geo.index else "", "RIN": geo.loc[s, "rna integrity_number"] if s in geo.index else np.nan,
                      "Read pairs (M)": round(qc.loc[s, "input_read_pairs"] / 1e6, 1), "Unique mapping %": qc.loc[s, "uniq_pct"], "Counted reads (M)": round(qc.loc[s, "counts_rev"] / 1e6, 1),
                      "RNA-seq status": "FAILED: " + FAILED_RNA[s] if s in FAILED_RNA else "pass"})
        else: r.update({"RNA library": "", "GEO sample": "", "RIN": np.nan, "Read pairs (M)": np.nan, "Unique mapping %": np.nan, "Counted reads (M)": np.nan, "RNA-seq status": "not sequenced"})
        for l, lab in (("metab", "Targeted metabolomics"), ("lipid", "Lipidomics")):
            I = inj[(l, tl)]
            if s in I.index:
                r[f"{lab} injection position"] = int(I.loc[s, "order"]); r[f"{lab} acquisition name"] = I.loc[s, "acq"]
                r[f"{lab} status"] = "FAILED injection" if (l == "metab" and t == "M" and d in FAILED_METAB) else "pass"
            else: r[f"{lab} injection position"] = np.nan; r[f"{lab} acquisition name"] = ""; r[f"{lab} status"] = "not run"
        U = runs[tl]
        if s in U.index: r["Untargeted run (POS and NEG share the index)"] = int(U.loc[s, "idx"]); r["Untargeted status"] = "pass"
        else: r["Untargeted run (POS and NEG share the index)"] = np.nan; r["Untargeted status"] = "not run"
        if r["RNA-seq status"] != "not sequenced" or r["Targeted metabolomics status"] != "not run": S.append(r)
S = pd.DataFrame(S)
wb = Workbook(); ws = wb.active; ws.title = "Donors"
def write(ws, df, fills=None, statuscols=()):
    ws.append(list(df.columns))
    for c in ws[1]: c.fill = Hd; c.font = Font(bold=True, color="FFFFFF"); c.alignment = Alignment(wrap_text=True, vertical="center")
    ws.row_dimensions[1].height = 60
    for i, (_, r) in enumerate(df.iterrows()):
        ws.append([None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v) for v in r.values])
        for j, col in enumerate(df.columns):
            cell = ws.cell(row=i + 2, column=j + 1)
            if fills is not None and col in fills[i]: cell.fill = fills[i][col]
            if col in statuscols: v = str(cell.value); cell.fill = Rd if v.startswith("FAILED") else (G if v == "pass" else Gy)
    for j, col in enumerate(df.columns): ws.column_dimensions[get_column_letter(j + 1)].width = 60 if col == "Notes" else max(11, min(34, len(str(col)) * 0.62 + 4))
    ws.freeze_panes = "B2"; ws.auto_filter.ref = ws.dimensions
write(ws, D, fills); ws2 = wb.create_sheet("Samples"); write(ws2, S, statuscols=("RNA-seq status", "Targeted metabolomics status", "Lipidomics status", "Untargeted status"))
ws3 = wb.create_sheet("Counts"); cnt = [("Donors with metadata", len(D))]
for c in [x for x in D.columns if x.startswith("USE:") or x.startswith("In both") or x.startswith("RNA-seq")]: cnt.append((c, int((D[c] == "yes").sum())))
ws3.append(["Set", "Donors marked yes"]); [ws3.append(list(x)) for x in cnt]
for c in ws3[1]: c.fill = Hd; c.font = Font(bold=True, color="FFFFFF")
ws3.column_dimensions["A"].width = 58; ws3.column_dimensions["B"].width = 20
ws4 = wb.create_sheet("Legend")
leg = [("Colour", "Meaning"), ("green", "use in this analysis"), ("red", "failed measurement: exclude"), ("amber", "usable sample, but this analysis lacks a covariate or carries a caution (see Notes)"), ("grey", "no data for this layer"), ("", ""),
       ("Source", "Detail"), ("Covariates", "donor workbook, sheet 'Original - Table 1' (unchanged)"),
       ("Coverage", "anterior, posterior and average epicardial fat coverage as recorded; tissue was sampled from the anterior LV, so anterior coverage is the exposure used in P8"),
       ("Comorbidity coding", "yes / no / missing. Blank, NA and N/A are missing. CAD: 'Y', 'Y* (mild)' and 'Y* (family)' = yes; 'N' and 'N* (family)' = no. The '(family)' note records family history as additional information and does not change the donor's own status; it is kept in its own column"),
       ("BMI class", "underweight <18.5; normal 18.5-24.9; overweight 25-29.9; obese >=30 (computed from BMI)"),
       ("RNA-seq", "80 libraries, 40 donors; GEO GSE334029. D55M failed ribo-depletion. 'QC-pass pairs' drops donor D55 from paired EAT + myocardium analyses (39 donors)"),
       ("Targeted metabolomics", "47 donors per tissue; eight myocardial injections failed (D10, D15, D21, D31, D33, D35, D47, D52), leaving 39; Metabolomics Workbench ST005210"),
       ("Lipidomics, untargeted", "47 donors per tissue, no sample-level failures found"),
       ("Built by", "scripts/70_sample_manifest.py")]
for x in leg: ws4.append(list(x))
for r_ in (1, 7):
    for c in ws4[r_]: c.fill = Hd; c.font = Font(bold=True, color="FFFFFF")
for r_, fl in ((2, G), (3, Rd), (4, Am), (5, Gy)): ws4.cell(row=r_, column=1).fill = fl
ws4.column_dimensions["A"].width = 26; ws4.column_dimensions["B"].width = 150
out = MANIFEST_XLSX; wb.save(out); print("wrote", out); print(pd.DataFrame(cnt, columns=["set", "n"]).to_string(index=False)); print("samples sheet rows:", len(S))
