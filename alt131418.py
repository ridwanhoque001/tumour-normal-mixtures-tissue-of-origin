"""EXPLORATORY, post hoc: GSE131418 with one probe per gene (highest mean signal) instead of averaging all probes."""
import os, numpy as np, pandas as pd
D="data_liver"; O="data_exp131418"; os.makedirs(O,exist_ok=True)
meta=pd.read_csv("data_locked14/crc131418_meta.csv",dtype=str)
ann=pd.read_csv(f"{D}/GSE131418_annot.csv.gz")
def one(x):
    x=str(x).strip(); return None if (not x or x.lower()=="nan" or "///" in x) else x
p2s={p:one(s) for p,s in zip(ann.V1,ann.V2) if one(s)}
parts=[]
for f in ("GSE131418_MCC.txt.gz","GSE131418_Consortium.txt.gz"):
    t=pd.read_csv(f"{D}/{f}",sep="\t",index_col=0)
    t.columns=[c.strip().strip('"') for c in t.columns]; t.index=[str(i).strip().strip('"') for i in t.index]
    t=t[[c for c in t.columns if c in set(meta["sample"])]].apply(pd.to_numeric,errors="coerce")
    t=t.loc[t.index.intersection(list(p2s))]
    t["g"]=[p2s[i] for i in t.index]; t["m"]=t.drop(columns="g").mean(axis=1)
    t=t.sort_values("m",ascending=False).drop_duplicates("g").set_index("g").drop(columns="m")
    parts.append(t)
e=pd.concat(parts,axis=1); e.index.name="gene_symbol"
e.astype(np.float32).to_parquet(f"{O}/crc131418_expr.parquet"); meta.to_csv(f"{O}/crc131418_meta.csv",index=False)
print(e.shape)
