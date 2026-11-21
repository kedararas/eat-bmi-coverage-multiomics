"""Step 3b: sample-level quality of the targeted tables. Are the eight low myocardial injections failed measurements?
Evidence used: scale relative to pooled QC, profile correlation with the other samples, with pooled QC and with NIST plasma, by ion mode, and the lipidomics run of the same donors."""
import os, re, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
O = f"{OUT_DIR}/targeted"; log = open(f"{O}/31_targeted_sample_qc.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
md = pd.read_csv(f"{OUT_DIR}/donor_metadata.csv", index_col=0)
for layer in ("metab", "lipid"):
    for tissue in ("EAT", "myo"):
        raw = pd.read_csv(f"{O}/{layer}_{tissue}_raw_sheet.csv", index_col=0); inj = pd.read_csv(f"{O}/{layer}_{tissue}_injections.csv")
        dat = pd.read_csv(f"{O}/{layer}_{tissue}_data_with_ids.csv", index_col=0); L = np.log2(dat)
        qc = np.log2(raw[inj.acq[inj.type == "QC"]]).mean(axis=1); nist = np.log2(raw[inj.acq[inj.type == "NIST"]]).mean(axis=1)
        med = L.median(); lo = med[med < med.median() - 3].index.tolist()      # more than 8-fold below the median sample
        P(f"\n===== {layer} {tissue}: samples more than 8-fold below the median sample: {len(lo)} {lo}")
        order = inj.set_index("sample").order
        if lo:
            P("   injection positions of those samples:", sorted(int(order[s]) for s in lo), "| all sample positions run from", int(inj.order[inj.type == "sample"].min()), "to", int(inj.order[inj.type == "sample"].max()))
            good = [s for s in L.columns if s not in lo]; ref = L[good].median(axis=1)
            cg = [stats.spearmanr(L[s], L[[g for g in good if g != s]].median(axis=1))[0] for s in good]
            P("   Spearman of each good sample's profile with the median of the other good samples: min %.2f median %.2f" % (min(cg), np.median(cg)))
            for s in lo:
                P(f"   {s}: fold below good-sample median {2 ** (ref.median() - L[s].median()):.0f}x | Spearman with good-sample profile {stats.spearmanr(L[s], ref)[0]:.2f}, with pooled QC {stats.spearmanr(L[s], qc)[0]:.2f}, with NIST plasma {stats.spearmanr(L[s], nist)[0]:.2f}")
            P("   pooled QC profile vs good-sample profile: Spearman %.2f | NIST vs good-sample profile %.2f" % (stats.spearmanr(qc, ref)[0], stats.spearmanr(nist, ref)[0]))
            if layer == "metab":
                pos = L.index.str.contains("_pos", case=False); neg = L.index.str.contains("_neg", case=False)
                P("   good samples relative to pooled QC: positive-mode analytes median %.1fx, negative-mode %.1fx" % (2 ** L.loc[pos, good].median().median(), 2 ** L.loc[neg, good].median().median()))
                P("   low samples relative to pooled QC: positive-mode median %.2fx, negative-mode %.2fx" % (2 ** L.loc[pos, lo].median().median(), 2 ** L.loc[neg, lo].median().median()))
            d = md.reindex([s[:-1] for s in L.columns]); d.index = L.columns
            P("   BMI of low samples: mean %.1f (n %d) vs others %.1f (n %d); t-test p %.3f" % (d.bmi[lo].mean(), len(lo), d.bmi[good].mean(), len(good), stats.ttest_ind(d.bmi[lo], d.bmi[good], equal_var=False)[1]))
            P("   BMI of low samples:", {s: float(d.bmi[s]) for s in lo})
        d = md.reindex([s[:-1] for s in L.columns]); d.index = L.columns
        keep = [s for s in L.columns if s not in lo]
        r, p = stats.pearsonr(med[keep], d.bmi[keep]); ro, po = stats.pearsonr(med[keep], order[keep].astype(float))
        P(f"   sample median (log2) among retained samples: SD {med[keep].std():.2f} log2 units, range {2 ** (med[keep].max() - med[keep].min()):.1f}-fold | r with BMI {r:+.2f} (p {p:.3f}) | r with injection order {ro:+.2f} (p {po:.3f})")
        r2, p2 = stats.pearsonr(d.bmi[keep], order[keep].astype(float)); P(f"   BMI vs injection order among retained samples: r {r2:+.2f} (p {p2:.3f})")
# same donors in lipidomics: are the eight low there?
lm = np.log2(pd.read_csv(f"{O}/lipid_myo_data_with_ids.csv", index_col=0)).median()
eight = ["D52M", "D15M", "D47M", "D21M", "D31M", "D35M", "D33M", "D10M"]
P("\nmyocardial lipidomics medians of the eight donors (linear):", {s: round(float(2 ** lm[s]), 2) for s in eight}, "| all-sample median %.2f" % (2 ** lm.median()))
