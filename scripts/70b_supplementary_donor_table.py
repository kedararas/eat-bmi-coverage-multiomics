"""Supplementary Data donor table (Table S1): a publishable, de-identified donor file.
Built from:
  - Sample Manifest (script 70): demographics, comorbidity coding, cause of death, LVEF and the per-layer USE flags;
  - out/donor_metadata_masks.csv: mask-derived anterior and posterior coverage, the values every coverage analysis uses;
  - out/cardiac_history.csv: recorded heart disease (donor workbook, 'Original' sheet) and the structural-disease flag used in script 96.
Left out on purpose: procurement dates, donor UID (procurement-organisation ID), freezer and RNA location IDs, the workbook's recorded coverage values,
the 'Vein Diagram' sheet. Race groups with one donor (Pacific Islander) merged into Other. Ages above 89 would be top-coded (none present; maximum checked below).
Output: out/supplementary/Supplementary_Data_donor_metadata.xlsx"""
import os, numpy as np, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
man = pd.read_excel(MANIFEST_XLSX, sheet_name="Donors").set_index("Donor")
msk = pd.read_csv(os.path.join(OUT_DIR, "donor_metadata_masks.csv")).set_index("DONOR ID")
ch = pd.read_csv(os.path.join(OUT_DIR, "cardiac_history.csv")).set_index("donor")
assert man.index.equals(msk.index) or set(man.index) == set(msk.index), "donor lists differ"
assert man["Age"].max() <= 89, "age above 89: top-code before release"

def bmi_class(b):
    return "" if pd.isna(b) else ("< 18.5" if b < 18.5 else "18.5-24.9" if b < 25 else "25.0-29.9" if b < 30 else ">= 30")
yn = lambda v: "" if pd.isna(v) else str(v)

rows = []
for d in man.index:
    m = man.loc[d]
    rna = "yes" if m["USE: transcriptome (QC-pass pairs)"] == "yes" else ("excluded (failed myocardial library)" if m["RNA-seq EAT library"] == "yes" else "no")
    rows.append({
        "Donor": d, "Age (years)": m["Age"], "Sex": m["Sex"], "Race/ethnicity (as recorded)": ("Other" if m["Race"] == "Pacific Islander" else m["Race"]), "BMI (kg/m2)": m["BMI"], "BMI category (kg/m2)": bmi_class(m["BMI"]),
        "EAT coverage, anterior (%)": round(msk.loc[d, "efc_ant"], 2) if not pd.isna(msk.loc[d, "efc_ant"]) else np.nan,
        "EAT coverage, posterior (%)": round(msk.loc[d, "efc_post"], 2) if not pd.isna(msk.loc[d, "efc_post"]) else np.nan,
        "Cause of death": m["Cause of death"], "Diabetes": yn(m["Diabetes"]), "Hypertension": yn(m["Hypertension"]),
        "CAD (coded)": yn(m["CAD (coded)"]), "CAD family history noted": yn(m["CAD family history noted"]), "Smoker": yn(m["Smoker"]),
        "Recorded heart disease": yn(ch.loc[d, "heart_disease_original"]) if d in ch.index else "",
        "Structural heart disease (sensitivity exclusion)": yn(ch.loc[d, "structural_disease"]) if d in ch.index else "",
        "LVEF": m["LVEF"],
        "RNA-seq (39-donor set)": rna,
        "Targeted metabolomics, EAT": m["USE: targeted metabolomics EAT"], "Targeted metabolomics, myocardium": m["USE: targeted metabolomics myocardium"],
        "Lipidomics, EAT": m["USE: lipidomics EAT"], "Lipidomics, myocardium": m["USE: lipidomics myocardium"],
        "Untargeted metabolomics, EAT": m["USE: untargeted EAT"], "Untargeted metabolomics, myocardium": m["USE: untargeted myocardium"],
    })
T = pd.DataFrame(rows)

legend = [
    ("Column", "Definition"),
    ("Donor", "Study donor code (D01-D59). Not linked to any procurement-organisation identifier in this file."),
    ("Race/ethnicity (as recorded)", "As recorded in the donor history, where race and Hispanic ethnicity share one field. Groups with a single donor are shown as Other."),
    ("BMI category (kg/m2)", "Derived from BMI with WHO cut-offs."),
    ("EAT coverage, anterior / posterior (%)", "Percentage of the ventricular surface (below the atrioventricular groove) covered by epicardial fat, from freehand masks drawn on the heart photographs before any molecular data analysis: 100 x (1 - exposed-myocardium pixels / ventricular-surface pixels). These are the values used in every coverage analysis (Supporting Methods S2). Blank: no usable photograph."),
    ("Diabetes, Hypertension, Smoker", "As recorded in the donor history; blank = not recorded."),
    ("CAD (coded)", "yes = recorded coronary artery disease (including 'mild'); family history alone coded no and noted in the next column."),
    ("Recorded heart disease", "Free-text cardiac history as recorded."),
    ("Structural heart disease", "Recorded infarction or ischemic disease, heart failure or cardiomyopathy, or ejection fraction below 0.40; these donors were removed in the structural-disease sensitivity analysis."),
    ("LVEF", "Left ventricular ejection fraction as recorded (fraction)."),
    ("RNA-seq (39-donor set)", "yes = in the 39-donor transcriptome set; D55 was sequenced but excluded because its myocardial library failed."),
    ("Omics columns", "yes = sample used in that layer's analysis; no = no sample or sample excluded (e.g. failed myocardial metabolomics injections, Supporting Methods S5)."),
    ("Not included", "Procurement dates, procurement-organisation donor IDs and storage locations are withheld to protect donor privacy."),
]
counts = [("Donors listed", len(T)), ("With anterior coverage", int(T["EAT coverage, anterior (%)"].notna().sum())),
          ("RNA-seq 39-donor set", int((T["RNA-seq (39-donor set)"] == "yes").sum())),
          ("Targeted metabolomics, EAT", int((T["Targeted metabolomics, EAT"] == "yes").sum())),
          ("Lipidomics, EAT", int((T["Lipidomics, EAT"] == "yes").sum())),
          ("Untargeted metabolomics, EAT", int((T["Untargeted metabolomics, EAT"] == "yes").sum())),
          ("Structural heart disease = yes", int((T["Structural heart disease (sensitivity exclusion)"] == "yes").sum()))]

wb = Workbook(); ws = wb.active; ws.title = "Donors"
ws.append(list(T.columns))
for r in T.itertuples(index=False): ws.append([None if (isinstance(v, float) and np.isnan(v)) else v for v in r])
for c in ws[1]: c.font = Font(bold=True); c.alignment = Alignment(wrap_text=True, vertical="top")
for i, col in enumerate(T.columns, 1): ws.column_dimensions[get_column_letter(i)].width = max(10, min(34, len(col) * 0.8))
ws.freeze_panes = "B2"
wl = wb.create_sheet("Legend")
for r in legend: wl.append(r)
wl.append(()); wl.append(("Counts", ""))
for r in counts: wl.append(r)
for c in wl[1]: c.font = Font(bold=True)
wl.column_dimensions["A"].width = 38; wl.column_dimensions["B"].width = 110
for row in wl.iter_rows():
    for c in row: c.alignment = Alignment(wrap_text=True, vertical="top")
out = os.path.join(OUT_DIR, "supplementary", "Supplementary_Data_donor_metadata.xlsx")
wb.save(out); print("wrote", out)
for k, v in counts: print(f"{k}: {v}")
print("columns:", list(T.columns))
