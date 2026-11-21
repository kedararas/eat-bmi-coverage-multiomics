"""Step 1b: the gene-count matrix used by every transcriptome analysis.
STAR reverse-strand column (column 4) of all 80 libraries; ERCC spike-in rows dropped; Ensembl version suffixes stripped and the _PAR_Y copies of
pseudo-autosomal genes folded into their X copy. Output: out/rna_counts_folded_60623.csv.gz (60,623 genes x 80 libraries)."""
import os, re, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
log = open(f"{OUT_DIR}/11_rna_counts_folded.log", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
cols = {}
for t in sorted(glob.glob(f"{STAR_COUNTS}/*_ReadsPerGene.out.tab")):
    m = re.search(r"-(D\d+[AM])-", os.path.basename(t))
    if not m: continue
    s = m.group(1)
    d = pd.read_csv(t, sep="\t", header=None, index_col=0); cols[s] = d[~d.index.str.startswith("N_")][3]
star = pd.DataFrame(cols)
par = star.index[star.index.str.endswith("_PAR_Y")]; ercc = star.index[star.index.str.startswith("ERCC")]
P("rows: total", len(star), "| ERCC spike-in rows", len(ercc), "| _PAR_Y rows", len(par), "| remaining", len(star) - len(ercc) - len(par))
P("total reads on _PAR_Y rows across 80 libraries:", int(star.loc[par].values.sum()), "| on ERCC rows:", int(star.loc[ercc].values.sum()))
base = star.index.str.replace(r"\.\d+(_PAR_Y)?$", "", regex=True)
folded = star[~star.index.isin(ercc)].groupby(base[~star.index.isin(ercc)]).sum()
aff = sorted(set(base[star.index.isin(par)]) & set(folded.index[(star.loc[par].groupby(base[star.index.isin(par)]).sum().sum(axis=1) > 0).reindex(folded.index, fill_value=False)]))
P("genes whose counts change by folding (non-zero PAR_Y reads):", len(aff), aff)
folded.to_csv(f"{OUT_DIR}/rna_counts_folded_60623.csv.gz")
P("wrote out/rna_counts_folded_60623.csv.gz", folded.shape)
