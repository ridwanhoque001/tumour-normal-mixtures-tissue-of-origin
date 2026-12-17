"""Run 25 part C: CUP-AI-Dx (Zhao et al. 2020) released model, applied unchanged (RUN25_PLAN.md).
Input as the authors specify: log2(TPM+1) of 791 genes (Entrez IDs, file order), z-scored within each sample.
Genes absent from our matrices are set to 0 after z-scoring (the sample mean); the count is reported."""
import os, sys, json, glob
os.environ["TF_USE_LEGACY_KERAS"] = "1"; os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np, pandas as pd, tf_keras as k
EXT = "/home/claude/rerun/ext"; D = "/mnt/user-data/uploads/Cancer Dataset/pancan_work/"; L = "/home/claude/rerun/work/data_locked14/"
gi = pd.read_csv(f"{EXT}/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"], dtype=str)
e2s = dict(zip(gi.GeneID, gi.Symbol))
feat = [x.strip()[1:] for x in open(f"{EXT}/CUP-AI-Dx/data/features_791.csv")]
sym = [e2s.get(x, "NA_" + x) for x in feat]
lab = {int(a): b for a, b in json.load(open(f"{EXT}/CUP-AI-Dx/data/label_encoding.json")).items()}
model = k.models.load_model(f"{EXT}/CUP-AI-Dx/models/inception_net_1d.h5", compile=False)

def prep(log_tpm1):                       # genes x samples DataFrame, log2(TPM+1)
    have = [s in log_tpm1.index for s in sym]
    A = np.zeros((log_tpm1.shape[1], len(sym)), np.float32)
    sub = log_tpm1.reindex([s for s in sym if s in log_tpm1.index]).to_numpy(np.float32).T
    idx = np.where(have)[0]
    mu = sub.mean(1, keepdims=True); sd = sub.std(1, keepdims=True) + 1e-9
    A[:, idx] = (sub - mu) / sd
    return A[:, :, None], int(np.sum(have))

def predict(log_tpm1):
    X, nh = prep(log_tpm1); P = model.predict(X, verbose=0, batch_size=256)
    return P, nh

out = {"genes_total": len(sym)}
def summarise(name, P, nh, truth_sets, liver):
    pred = np.array([lab[i] for i in P.argmax(1)])
    corr = np.array([p in t for p, t in zip(pred, truth_sets)])
    r = {"n": int(len(pred)), "genes_present": nh, "accuracy": float(corr.mean()),
         "liver_n": int(liver.sum()), "liver_accuracy": float(corr[liver].mean()) if liver.any() else None,
         "false_LIHC_liver": float(np.mean(pred[liver] == "LIHC")) if liver.any() else None,
         "top_prob_median": float(np.median(P.max(1)))}
    out[name] = r; print(name, r, flush=True)

# --- TCGA primaries in Toil (log2(TPM+0.001) -> log2(TPM+1)); most were in CUP-AI-Dx training, so this checks the pipeline only
toil = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "toil_superset_part*.parquet"))]).set_index("gene_symbol")
tph = pd.read_csv(D + "toil_phenotype.tsv", sep="\t", encoding="latin-1").set_index("sample")
info = pd.read_csv("/mnt/user-data/uploads/Cancer Dataset/sample_info_with_cancer_type.csv")
p2c = dict(zip(info["patient_barcode"], info["cancer_type"]))
cols = [c for c in toil.columns if c.startswith("TCGA") and c[13:15] in ("01", "03") and isinstance(p2c.get(c[:12]), str)]
truth = [{"COAD": "COADREAD", "READ": "COADREAD"}.get(p2c[c[:12]], p2c[c[:12]]) for c in cols]
T = np.log2(np.power(2.0, toil[cols]) - 0.001 + 1).clip(lower=0)
P, nh = predict(T); summarise("tcga_toil_primaries", P, nh, [{t} for t in truth], np.zeros(len(cols), bool))

# --- MET500 (same patient selection as run 24: one biopsy per patient, poly-A first, 20 cohort groups)
GROUPS = {"BRCA": ["BRCA"], "PRAD": ["PRAD"], "SARC": ["SARC"], "CHOL": ["CHOL"], "HNSC": ["HNSC"], "LUNG": ["LUAD", "LUSC"], "BLCA": ["BLCA"],
          "SKCM": ["SKCM"], "PAAD": ["PAAD"], "OV": ["OV"], "ESCA": ["ESCA"], "COLO": ["COADREAD"], "ACC": ["ACC"], "STAD": ["STAD"],
          "KDNY": ["KIRC", "KIRP", "KICH"], "HCC": ["LIHC"], "GBM": ["GBM", "LGG"], "THYM": ["THYM"], "THCA": ["THCA"], "TGCT": ["TGCT"]}
met = pd.read_parquet(D + "met500_superset.parquet").set_index("gene_symbol")
mclin = pd.read_csv(D + "met500_clinical.tsv", sep="\t").set_index("Sample_id").loc[met.columns]
mclin["prep"] = np.where(mclin.index.str.contains("-poly-"), "polyA", "capture")
mk = mclin[mclin["cohort"].isin(GROUPS)].sort_values("prep", ascending=False); mk = mk[~mk["sample_source"].duplicated()]
M = np.log2(np.power(2.0, met[mk.index]) - 0.001 + 1).clip(lower=0)
P, nh = predict(M)
liver = (mk["biopsy_tissue"].fillna("NA").to_numpy() == "liver")
summarise("met500_all", P, nh, [set(GROUPS[c]) for c in mk["cohort"]], liver)
nl = mk["cohort"].to_numpy() != "HCC"
summarise("met500_liver_nonHCC", P[liver & nl], nh, [set(GROUPS[c]) for c in mk["cohort"][liver & nl]], np.ones((liver & nl).sum(), bool))

# --- liver cohorts (RNA-seq FPKM -> TPM; arrays are outside the tool's design and are reported separately)
lab_of = {"COLO": {"COADREAD"}, "PRAD": {"PRAD"}}
for c, kind in [("crc50760", "fpkm"), ("prad126078", "fpkm"), ("crc18549", "array"), ("crc159216", "array")]:
    e = pd.read_parquet(L + f"{c}_expr.parquet"); m = pd.read_csv(L + f"{c}_meta.csv", dtype=str).set_index("sample")
    s = m.index[(m["kind"] == "met") & (m["site"].str.lower() == "liver")]; e = e[s]
    X = np.log2(e / e.sum(0) * 1e6 + 1) if kind == "fpkm" else e
    P, nh = predict(X)
    summarise(f"{c}_liver_{kind}", P, nh, [lab_of[x] for x in m.loc[s, "label"]], np.ones(len(s), bool))
json.dump(out, open("/home/claude/rerun/work/cupai/cupai_results.json", "w"), indent=1)
