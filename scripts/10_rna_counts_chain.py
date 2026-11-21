"""Step 1: RNA-seq count chain and library QC, all 80 libraries.
Inputs: STAR ReadsPerGene.out.tab and Log.final.out per library (data/rna/), the count matrix deposited at GEO (GSE334029) as a check.
Library files are recognised by the sample code in their name, '-<donor><A|M>-' (A = epicardial fat, M = myocardium).
Output: out/rna_library_qc.csv, out/rna_counts_star_col4.csv.gz, log."""
import os, re, glob, gzip, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
log = open(f"{OUT_DIR}/10_rna_counts_chain.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")

tabs = sorted(glob.glob(f"{STAR_COUNTS}/*_ReadsPerGene.out.tab"))
libs = [t for t in tabs if re.search(r"-D\d+[AM]-", os.path.basename(t))]
P("ReadsPerGene files:", len(tabs), "| study libraries:", len(libs), "| other:", len(tabs) - len(libs))
cols = {}; qc = []
for t in libs:
    lib = os.path.basename(t).replace("_ReadsPerGene.out.tab", ""); samp = re.search(r"-(D\d+[AM])-", lib).group(1)
    d = pd.read_csv(t, sep="\t", header=None, names=["gene", "unstr", "fwd", "rev"])
    n = d[d.gene.str.startswith("N_")].set_index("gene"); g = d[~d.gene.str.startswith("N_")].set_index("gene")
    cols[samp] = g["rev"]
    qc.append(dict(sample=samp, library=lib, genes=len(g), counts_rev=int(g.rev.sum()), counts_fwd=int(g.fwd.sum()), counts_unstr=int(g.unstr.sum()),
                   frac_rev=g.rev.sum() / (g.rev.sum() + g.fwd.sum()), N_unmapped=int(n.loc["N_unmapped", "rev"]), N_multimapping=int(n.loc["N_multimapping", "rev"]),
                   N_noFeature_rev=int(n.loc["N_noFeature", "rev"]), N_ambiguous_rev=int(n.loc["N_ambiguous", "rev"])))
star = pd.DataFrame(cols); qc = pd.DataFrame(qc).set_index("sample")
P("STAR matrix:", star.shape, "| identical gene order in all tabs:", all((star.index == cols[s].index).all() for s in cols))
P("strandedness: fraction of gene counts on reverse strand, min %.3f median %.3f max %.3f" % (qc.frac_rev.min(), qc.frac_rev.median(), qc.frac_rev.max()))

# STAR Log.final.out
for f in glob.glob(f"{STAR_LOGS}/*_Log.final.out"):
    m = re.search(r"-(D\d+[AM])-", os.path.basename(f))
    if not m: continue
    txt = open(f).read(); g = lambda k: re.search(re.escape(k) + r"\s*\|\s*([\d.]+)", txt).group(1)
    s = m.group(1)
    qc.loc[s, "input_read_pairs"] = int(g("Number of input reads")); qc.loc[s, "avg_input_len"] = float(g("Average input read length"))
    qc.loc[s, "uniq_pct"] = float(g("Uniquely mapped reads %")); qc.loc[s, "multi_pct"] = float(g("% of reads mapped to multiple loci"))
P("STAR logs found for", int(qc.input_read_pairs.notna().sum()), "of", len(qc), "libraries")
P("input read pairs (M): min %.1f median %.1f max %.1f" % tuple(qc.input_read_pairs.quantile([0, .5, 1]) / 1e6))
P("average input length (both mates): min %.0f max %.0f" % (qc.avg_input_len.min(), qc.avg_input_len.max()))
P("unique mapping %%: min %.1f median %.1f max %.1f" % tuple(qc.uniq_pct.quantile([0, .5, 1])))
P("libraries with unique mapping < 60 %:", qc[qc.uniq_pct < 60][["library", "uniq_pct", "counts_rev"]].to_dict("records"))

base = star.index.str.replace(r"\.\d+$", "", regex=True)
suffix = star.index.str.extract(r"\.\d+(_PAR_Y)?$")[0].fillna("")
P("STAR gene IDs:", len(star), "| unique after stripping version:", base.nunique(), "| _PAR_Y rows:", int((suffix == "_PAR_Y").sum()))
agg = star.groupby(base.values).sum()        # version-stripped, duplicate IDs summed
# GEO matrix
geo = pd.read_csv(GEO_COUNTS, index_col=0)
P("GEO matrix:", geo.shape, "| same gene IDs as STAR tabs:", bool((geo.index == star.index).all()) if len(geo) == len(star) else "length differs %d vs %d" % (len(geo), len(star)))
gi = geo.index.intersection(star.index)
P("GEO vs STAR reverse column: genes compared %d, mismatching cells %d" % (len(gi), int((geo.loc[gi, star.columns].values != star.loc[gi].values).sum())))
P("genes in STAR tabs not in GEO:", len(star.index.difference(geo.index)), list(star.index.difference(geo.index)[:5]), "| in GEO not in STAR:", len(geo.index.difference(star.index)))

# library content
mt = star.index.to_series().str.replace(r"\.\d+.*$", "", regex=True)
qc["detected_genes"] = (star > 0).sum()
qc.to_csv(f"{OUT_DIR}/rna_library_qc.csv"); agg.to_csv(f"{OUT_DIR}/rna_counts_star_col4.csv.gz")
P("wrote out/rna_library_qc.csv and out/rna_counts_star_col4.csv.gz (", agg.shape, ")")
