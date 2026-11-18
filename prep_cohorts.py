"""Run 14: build native-format gene-level matrices and sample tables for the liver locked test.

Follows LIVER_LOCKED_PLAN.md: submitter-processed values, probes mapping to exactly one gene symbol,
probes averaged per symbol within sample (arrays), RNA-seq values summed per symbol. No centring,
no cross-sample normalisation. Writes data_locked14/<cohort>_expr.parquet and <cohort>_meta.csv.
"""
import gzip, io, os, re, tarfile, sys
import numpy as np, pandas as pd

D = "data_liver"; O = "data_locked14"; os.makedirs(O, exist_ok=True)


def series_meta(fn):
    rows = {}
    for ln in gzip.open(fn, "rt", errors="replace"):
        if ln.startswith("!Sample_"):
            k, *v = ln.rstrip("\n").split("\t"); rows.setdefault(k, []).append([x.strip('"') for x in v])
        if ln.startswith("!series_matrix_table_begin"):
            break
    return rows


def char(m, key):
    for col in m["!Sample_characteristics_ch1"]:
        if any(x.startswith(key + ": ") for x in col):
            return [x.split(": ", 1)[1] if ": " in x else "" for x in col]
    raise KeyError(key)


def series_table(fn):
    lines = []
    on = False
    for ln in gzip.open(fn, "rt", errors="replace"):
        if ln.startswith("!series_matrix_table_begin"):
            on = True; continue
        if ln.startswith("!series_matrix_table_end"):
            break
        if on:
            lines.append(ln)
    t = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0)
    t.index = t.index.astype(str)
    return t.apply(pd.to_numeric, errors="coerce")


def collapse(values, probe2sym):
    """Average probes mapping to one symbol (probes with no or multiple symbols dropped)."""
    s = pd.Series(probe2sym)
    keep = values.index.intersection(s.index)
    v = values.loc[keep]
    v.index = s.loc[keep].to_numpy()
    return v.groupby(level=0).mean()


def save(name, expr, meta):
    expr = expr.loc[:, meta["sample"]]
    expr.index.name = "gene_symbol"
    expr.astype(np.float32).to_parquet(os.path.join(O, f"{name}_expr.parquet"))
    meta.to_csv(os.path.join(O, f"{name}_meta.csv"), index=False)
    print(f"{name}: {expr.shape[0]} genes x {expr.shape[1]} samples; "
          f"patients {meta['patient'].nunique()}; sites {meta['site'].value_counts().to_dict()}; kind {meta['kind'].value_counts().to_dict()}")


def one_symbol(x):
    x = str(x).strip()
    if not x or x.lower() == "nan" or "///" in x:
        return None
    return x


# ------------------------------------------------------------------ GSE131418 (GPL15048, probe-level files)
m = series_meta(os.path.join(D, "GSE131418_series_matrix.txt.gz"))
title = m["!Sample_title"][0]
meta = pd.DataFrame({"sample": title, "gsm": m["!Sample_geo_accession"][0], "patient": m["!Sample_source_name_ch1"][0],
                     "kind": char(m, "tumor type"), "site": char(m, "site of metastasis")})
meta = meta[meta["kind"].eq("METASTASIS")].copy()
meta["patient"] = np.where(meta["sample"].str.startswith("mcc"), "MCC_", "CONS_") + meta["patient"]
meta["kind"] = "met"; meta["site"] = meta["site"].str.lower(); meta["label"] = "COLO"; meta["study"] = "GSE131418"
ann = pd.read_csv(os.path.join(D, "GSE131418_annot.csv.gz"))
p2s = {p: one_symbol(s) for p, s in zip(ann["V1"], ann["V2"]) if one_symbol(s)}
parts = []
for f in ("GSE131418_MCC.txt.gz", "GSE131418_Consortium.txt.gz"):
    t = pd.read_csv(os.path.join(D, f), sep="\t", index_col=0)
    t.columns = [c.strip().strip('"') for c in t.columns]
    t.index = [str(i).strip().strip('"') for i in t.index]
    t = t[[c for c in t.columns if c in set(meta["sample"])]]
    parts.append(collapse(t.apply(pd.to_numeric, errors="coerce"), p2s))
expr = pd.concat(parts, axis=1)
meta = meta[meta["sample"].isin(expr.columns)]
save("crc131418", expr, meta)

# ------------------------------------------------------------------ GPL570 / GPL17586 annotations
def gpl570():
    lines = []; on = False
    for ln in gzip.open(os.path.join(D, "GPL570.annot.gz"), "rt", errors="replace"):
        if ln.startswith("!platform_table_begin"): on = True; continue
        if ln.startswith("!platform_table_end"): break
        if on: lines.append(ln)
    a = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str)
    return {p: one_symbol(s) for p, s in zip(a["ID"], a["Gene symbol"]) if one_symbol(s)}


def gpl17586():
    lines = [ln for ln in gzip.open(os.path.join(D, "GPL17586_table.txt.gz"), "rt", errors="replace")
             if not ln.startswith("!platform_table")]
    a = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str)
    out = {}
    for p, g in zip(a["ID"], a["gene_assignment"]):
        if not isinstance(g, str) or g.strip() in ("", "---"):
            continue
        syms = {part.split(" // ")[1].strip() for part in g.split(" /// ") if len(part.split(" // ")) > 1}
        syms.discard("---"); syms.discard("")
        if len(syms) == 1:
            out[p] = syms.pop()
    return out


# ------------------------------------------------------------------ GSE159216 (HTA 2.0)
f = os.path.join(D, "GSE159216_series_matrix.txt.gz"); m = series_meta(f)
meta = pd.DataFrame({"sample": m["!Sample_geo_accession"][0], "patient": ["P" + x for x in char(m, "patient number")]})
meta["kind"] = "met"; meta["site"] = "liver"; meta["label"] = "COLO"; meta["study"] = "GSE159216"
save("crc159216", collapse(series_table(f), gpl17586()), meta)

# ------------------------------------------------------------------ GSE18549 (GPL570, LCM; 96 study samples)
f = os.path.join(D, "GSE18549_series_matrix.txt.gz"); m = series_meta(f)
prim = char(m, "primary tumor site"); site = char(m, "metastatic tumor site")
meta = pd.DataFrame({"sample": m["!Sample_geo_accession"][0], "title": m["!Sample_title"][0], "prim": prim, "site": [s.lower() for s in site]})
meta = meta[meta["prim"].isin(["Colon", "Rectal"])].copy()
meta["patient"] = meta["sample"]; meta["kind"] = "met"; meta["label"] = "COLO"; meta["study"] = "GSE18549"
save("crc18549", collapse(series_table(f), gpl570()), meta.drop(columns=["title", "prim"]))

# ------------------------------------------------------------------ GSE50760 (RNA-seq FPKM)
m = series_meta(os.path.join(D, "GSE50760_series_matrix.txt.gz"))
gsm = m["!Sample_geo_accession"][0]; tissue = char(m, "tissue")
kind = {"primary colorectal cancer": "primary", "normal-looking surrounding colonic epithelium": "normal",
        "metastatic colorectal cancer to the liver": "met"}
cols = {}
with tarfile.open(os.path.join(D, "GSE50760_RAW.tar")) as tf:
    for mem in tf.getmembers():
        g = mem.name.split("_")[0]
        t = pd.read_csv(gzip.open(tf.extractfile(mem)), sep="\t", index_col=0)
        cols[g] = t.iloc[:, 0].groupby(level=0).sum()
expr = pd.DataFrame(cols)
patient = [re.search(r"AMC_(\d+)", n).group(1) for n in [mm.name for mm in tarfile.open(os.path.join(D, "GSE50760_RAW.tar")).getmembers()]]
p_of = {mm.name.split("_")[0]: "AMC_" + p for mm, p in zip(tarfile.open(os.path.join(D, "GSE50760_RAW.tar")).getmembers(), patient)}
meta = pd.DataFrame({"sample": gsm, "kind": [kind[t] for t in tissue]})
meta["patient"] = meta["sample"].map(p_of)
meta["site"] = np.where(meta["kind"].eq("met"), "liver", "colon"); meta["label"] = "COLO"; meta["study"] = "GSE50760"
save("crc50760", expr, meta)

# ------------------------------------------------------------------ GSE126078 (RNA-seq, patient tumours only)
m = series_meta(os.path.join(D, "GSE126078_series_matrix.txt.gz"))
t = m["!Sample_title"][0]; gsm = m["!Sample_geo_accession"][0]
idx = [i for i, x in enumerate(t) if x.startswith("CRPC")]
site = char(m, "tumor site"); pat = char(m, "patient")
meta = pd.DataFrame({"sample": [gsm[i] for i in idx], "patient": [pat[i] for i in idx],
                     "site": [site[i].replace("lymph node (LN)", "lymph node") for i in idx]})
meta["kind"] = "met"; meta["label"] = "PRAD"; meta["study"] = "GSE126078"
cols = {}
want = set(meta["sample"])
with tarfile.open(os.path.join(D, "GSE126078_RAW.tar")) as tf:
    for mem in tf.getmembers():
        g = mem.name.split("_")[0]
        if g not in want:
            continue
        x = pd.read_csv(gzip.open(tf.extractfile(mem)), sep="\t")
        x["Gene_symbol"] = x["Gene_symbol"].astype(str)
        cols[g] = x.groupby("Gene_symbol")["FPKM"].sum()
save("prad126078", pd.DataFrame(cols), meta)
