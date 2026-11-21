# Step 0d: donor flow for RNA-seq. Of the 59 banked donors, which were sequenced, and was selection on epicardial-fat RNA integrity?
# Reads the RIN columns of the donor workbook ('Vein Diagram - Table 1', the only sheet carrying RIN) and the cohort flags of out/donor_metadata.csv.
# It asserts nothing about biology; it reports the selection numbers behind the donor flow (Supporting Methods S1) and checks that the
# sequenced and unsequenced groups do not differ on what the paper tests.
import csv, os, sys, statistics as st
import openpyxl
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
MD = os.path.join(OUT_DIR, "donor_metadata.csv")
LOG = open(os.path.join(OUT_DIR, "00c_cohort_selection.log"), "w")

def say(s=""):
    print(s); LOG.write(s + "\n")

tt = lambda v: str(v).strip().lower() in ("1", "y", "yes", "true")

def fnum(v):
    try: return float(str(v).strip())
    except (TypeError, ValueError): return None

md = {x["DONOR ID"]: x for x in csv.DictReader(open(MD))}
ws = openpyxl.load_workbook(DONOR_XLSX, data_only=True)["Vein Diagram - Table 1"]   # the only sheet carrying RIN
hdr = [str(c.value).strip() if c.value else "" for c in ws[2]]; I = {h: i for i, h in enumerate(hdr)}
rec = []
for r in ws.iter_rows(min_row=3, values_only=True):
    d = str(r[0]).strip() if r[0] else ""
    if d not in md: continue
    rec.append(dict(donor=d, rinE=fnum(r[I["RIN Score EAT"]]), rinM=fnum(r[I["RIN Score MYO"]]),
                    sheet_rna=str(r[I["Transcriptomics"]]), rna=tt(md[d]["in_rna"]), met=tt(md[d]["in_metab"])))
assert len(rec) == 59, f"expected 59 donors, matched {len(rec)}"
A = [x for x in rec if x["rna"]]; B = [x for x in rec if not x["rna"]]
say(f"donors {len(rec)} | sequenced {len(A)} | not sequenced {len(B)} | metabolite panel {sum(1 for x in rec if x['met'])}"
    f" | both layers {sum(1 for x in rec if x['rna'] and x['met'])} | neither {sum(1 for x in rec if not x['rna'] and not x['met'])}")
say(f"RIN EAT recorded for {sum(1 for x in rec if x['rinE'] is not None)} of 59")

say("\n--- RNA integrity (donor workbook)")
for k, lab in (("rinE", "EAT"), ("rinM", "myocardium")):
    a = [x[k] for x in A if x[k] is not None]; b = [x[k] for x in B if x[k] is not None]
    say(f"   RIN {lab:11} sequenced n {len(a):2} mean {st.mean(a):.2f} range {min(a)} to {max(a)}"
        f" | not sequenced n {len(b):2} mean {st.mean(b):.2f} range {min(b)} to {max(b)}"
        f" | Welch p {stats.ttest_ind(a, b, equal_var=False).pvalue:.4f}")
lo = min(x["rinE"] for x in A if x["rinE"] is not None); hi = max(x["rinE"] for x in B if x["rinE"] is not None)
say(f"   lowest EAT RIN sequenced {lo} | highest EAT RIN not sequenced {hi} | {'separate' if hi < lo else 'OVERLAP'}")
assert hi < lo, "EAT RIN does not separate the two groups"
say("   not sequenced, RIN measured (EAT / myocardium / metabolite panel):")
for x in sorted((x for x in B if x["rinE"] is not None), key=lambda y: y["donor"]):
    say(f"      {x['donor']:4} EAT {x['rinE']:>4} | myo {x['rinM']:>4} | {'metab' if x['met'] else '-'}")
nr = sorted(x["donor"] for x in B if x["rinE"] is None)
say(f"   not sequenced, RIN never measured (n {len(nr)}): {', '.join(nr)}")

say("\n--- the sheet's Transcriptomics column is not the sequenced set")
mis = sorted(x["donor"] for x in B if tt(x["sheet_rna"]) or x["sheet_rna"].strip().upper().startswith("Y"))
say(f"   marked Y in the sheet but no library (n {len(mis)}): {', '.join(mis)}")
say("   Use in_rna in out/donor_metadata.csv (built from the libraries), not this column.")

say("\n--- not selective on what the paper tests")
for k, lab in (("bmi", "BMI"), ("efc_ant", "anterior coverage"), ("age", "age")):
    a = [float(md[x["donor"]][k]) for x in A if md[x["donor"]][k]]
    b = [float(md[x["donor"]][k]) for x in B if md[x["donor"]][k]]
    say(f"   {lab:18} sequenced n {len(a):2} mean {st.mean(a):5.1f} | not n {len(b):2} mean {st.mean(b):5.1f}"
        f" | Welch p {stats.ttest_ind(a, b, equal_var=False).pvalue:.3f}")
fem = lambda L: sum(1 for x in L if md[x["donor"]]["sex"].strip().lower().startswith("f"))
tab = [[fem(A), len(A) - fem(A)], [fem(B), len(B) - fem(B)]]
say(f"   female             sequenced {fem(A)}/{len(A)} | not {fem(B)}/{len(B)} | Fisher p {stats.fisher_exact(tab)[1]:.3f}")
say("\nDONE"); LOG.close()
