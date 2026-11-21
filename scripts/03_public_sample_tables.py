"""Step 0c: sample tables parsed from the GEO SOFT records.
  GSE334029 (this study): one row per library with the deposited sample characteristics -> out/public/GSE334029_sample_characteristics.csv
    (read by 22 and 70; used for RIN and as a check of the deposited covariates).
  GSE263644 (replication cohort): sample characteristics -> out/public/GSE263644_samples.csv; and the per-sample table used by scripts 80 and 82
    (count-table column, batch = first letter of the column name, patient number and tissue code from the sample title, library size, CPM of sex and
    tissue marker genes) -> out/replication/GSE263644_sample_table.csv."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from config import *
def soft(path, extra=()):
    S = []; cur = None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE"): cur = {"gsm": line.split("=", 1)[1].strip()}; S.append(cur)
        elif cur is None: continue
        elif line.startswith("!Sample_title"): cur["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1"):
            k, v = line.split("=", 1)[1].strip().split(": ", 1); cur[k.strip()] = v.strip()
        else:
            for tag, key in extra:
                if line.startswith(tag): cur.setdefault(key, line.split("=", 1)[1].strip())
    return pd.DataFrame(S)
# GSE334029
g = soft(GEO_SOFT, extra=(("!Sample_description = Library name:", "library"),))
g["library"] = g["library"].str.replace("Library name:", "", regex=False).str.strip()
g = g[sorted(g.columns)]; g.to_csv(os.path.join(OUT_DIR, "public", "GSE334029_sample_characteristics.csv"), index=False, lineterminator="\r\n")
print("GSE334029:", g.shape)
# GSE263644
s = soft(os.path.join(GEO_DIR, "GSE263644", "GSE263644_gsm.soft"), extra=(("!Sample_description", "description"), ("!Sample_instrument_model", "instrument")))
s.columns = [c if c in ("gsm", "title", "description", "instrument") else c.lower() for c in s.columns]
s["bmi"] = pd.to_numeric(s["bmi [kg/m2]"])
cols = ["gsm", "title"] + [c for c in s.columns if c not in ("gsm", "title", "instrument", "description", "bmi")] + ["bmi"]
s[cols].to_csv(os.path.join(OUT_DIR, "public", "GSE263644_samples.csv"), index=False)
C = pd.read_csv(os.path.join(GEO_DIR, "GSE263644", "GSE263644_counts.tsv.gz"), sep="\t"); M = C.drop(columns="gene_name").groupby(C.gene_name).sum()
t = s[cols].copy(); t["col"] = s["description"]; t["instrument"] = s["instrument"]
code = t.title.str.split("_").str[-1]
t["batch"] = t.col.str[0]; t["patient"] = code.str.extract(r"^(\d+)")[0].astype(int); t["tcode"] = code.str.replace(r"^\d+", "", regex=True)
lib = M.sum(); cpm = M / lib * 1e6; t["libsize_M"] = t.col.map(lib / 1e6)
for gname in ("XIST", "RPS4Y1", "ADIPOQ", "PLIN1", "UCP1", "TNNT2"): t[gname] = t.col.map(cpm.loc[gname])
t.to_csv(os.path.join(OUT_DIR, "replication", "GSE263644_sample_table.csv"), index=False)
print("GSE263644:", t.shape, "| tissues:", t.tissue.value_counts().to_dict(), "| batches:", t.batch.value_counts().to_dict())
