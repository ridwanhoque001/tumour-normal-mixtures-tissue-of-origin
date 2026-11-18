"""Part D cohorts (run 22): AURORA GSE209998 (all sites) and GSE162960 (rectal cancer: liver metastases, healthy liver, primaries)."""
import gzip, numpy as np, pandas as pd, os
O = "data_locked14"
def sm(fn):
    rows = {}
    for l in gzip.open(fn, "rt"):
        if l.startswith("!Sample_"):
            k, *v = l.rstrip("\n").split("\t"); v = [x.strip('"') for x in v]
            rows.setdefault(k, []).append(v)
    return rows
def char(rows, key):
    for v in rows["!Sample_characteristics_ch1"]:
        if v[0].startswith(key + ":"): return [x.split(": ", 1)[1] for x in v]
# AURORA
r = sm("geo_raw/GSE209998/GSE209998_series_matrix.txt.gz")
titles = [t.split("[")[1].rstrip("]") for t in r["!Sample_title"][0]]
gsm = r["!Sample_geo_accession"][0]
ex = pd.read_csv("geo_raw/GSE209998/GSE209998_AUR_129_raw_counts.txt.gz", sep="\t", index_col=0)
meta = pd.DataFrame({"sample": gsm, "title": titles, "patient": [t.split("-")[1] for t in titles], "site": [s.lower() for s in char(r, "tissue")],
                     "kind": ["met" if d.startswith("Metastatic") else "primary" for d in char(r, "disease")], "label": "BRCA", "study": "GSE209998"})
meta = meta[meta.title.isin(ex.columns)]
ex = ex[meta.title]; ex.columns = meta["sample"].tolist(); ex = ex.groupby(ex.index).sum()
ex.index.name = "gene_symbol"; ex.astype(np.float32).to_parquet(f"{O}/aurora_expr.parquet"); meta.drop(columns="title").to_csv(f"{O}/aurora_meta.csv", index=False)
print("AURORA", ex.shape, meta.groupby(["kind", "site"]).size().to_dict())
# GSE162960
r = sm("geo_raw/GSE162960/GSE162960_series_matrix.txt.gz")
titles = r["!Sample_title"][0]; gsm = r["!Sample_geo_accession"][0]; tis = char(r, "tissue"); pat = char(r, "patient")
ex = pd.read_csv("geo_raw/GSE162960/GSE162960_RSEM_counts.csv.gz", index_col=0)
h = pd.read_csv("geo_raw/hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], low_memory=False).dropna()
e2s = dict(zip(h.ensembl_gene_id, h.symbol))
ex.index = [e2s.get(i.split(".")[0]) for i in ex.index]; ex = ex[ex.index.notna()]; ex = ex.groupby(ex.index).sum()
kind = {"Liver metastasis": "met", "Healthy liver tissue": "normal"}
meta = pd.DataFrame({"sample": titles, "gsm": gsm, "patient": pat, "site": ["liver" if "liver" in t.lower() else "rectum" for t in tis],
                     "kind": [kind.get(t, "primary") for t in tis], "label": "COLO", "study": "GSE162960"})
meta = meta[meta["sample"].isin(ex.columns)]; ex = ex[meta["sample"]]
ex.index.name = "gene_symbol"; ex.astype(np.float32).to_parquet(f"{O}/crc162960_expr.parquet"); meta.to_csv(f"{O}/crc162960_meta.csv", index=False)
print("GSE162960", ex.shape, meta.groupby(["kind", "site"]).size().to_dict(), "patients with met", meta[meta.kind == "met"].patient.nunique())
