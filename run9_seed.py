"""Run 7: second external cohort (POG570, BC Cancer) for the key models; shares data code with runs 4 to 6.

One replicate for a given seed. Same patient splits as runs 2 and 3.

Blocks
  A  training interventions (PyTorch MLPs): plain, 5-member deep ensemble, PGD at three budgets,
     Gaussian noise, mixup, robust (gene dropout + PGD), in-silico admixture with TCGA normals,
     with all GTEx tissues, and with GTEx tissues of common metastatic sites (plus its ensemble)
  B  knowledge-guided fusion (gene, Reactome pathway and STRING graph branches) with
     permuted-pathway and permuted-graph controls
  C  literature baselines: logistic regression, nearest rank centroid (single-sample, TSP-like),
     SCOPE-style normal classes in the label space, and background-tissue subtraction (NNLS)
  D  selective prediction: confidence and shift scores, error-detection AUROC and risk-coverage
  E  conformal under shift: standard LAC, weighted LAC with a cross-fitted domain classifier
     (Tibshirani et al. 2019), and few-shot recalibration with k labelled MET500 patients
  F  open set and gate checks: TARGET paediatric tumours, Toil-processed TCGA normals, GTEx
     donors not used for augmentation

usage: python run4_seed.py DATA_DIR SAMPLE_INFO SEED OUT.json [quick]
"""
import sys, os, json, time, glob, warnings
import numpy as np, pandas as pd
from scipy.optimize import nnls
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.exceptions import ConvergenceWarning
import torch
from cp_lib import sets_for, ece, qhat
import torch_lib as TL

warnings.filterwarnings("ignore", category=ConvergenceWarning)
DD, INFO, SEED, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
QUICK = len(sys.argv) > 5
EPOCHS = 4 if QUICK else 60
T0 = time.time(); ALPHA = 0.10; NG = 2000
rng = np.random.default_rng(SEED)


def log(*a):
    print(f"[seed {SEED} {time.time() - T0:5.0f}s]", *a, flush=True)


# ================================================================== data (as run 3)
eb = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(DD, "ebpp_superset_part*.parquet")))])
eb = eb.set_index("gene_symbol").drop(columns=["entrez_id"])
samples = np.array(eb.columns)
info = pd.read_csv(INFO).set_index("sample_barcode").loc[samples].reset_index()
code = info["sample_type_code"].to_numpy(); patient = info["patient_barcode"].to_numpy()
ctype = info["cancer_type"].fillna("UNKNOWN").to_numpy()
met = pd.read_parquet(os.path.join(DD, "met500_superset.parquet")).set_index("gene_symbol")
mclin = pd.read_csv(os.path.join(DD, "met500_clinical.tsv"), sep="\t").set_index("Sample_id").loc[met.columns]
toil = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(DD, "toil_superset_part*.parquet")))]).set_index("gene_symbol")
toil = toil[~toil.index.duplicated()]
tph = pd.read_csv(os.path.join(DD, "toil_phenotype.tsv"), sep="\t", encoding="latin-1").set_index("sample")
COH = os.environ["COHORT"]                      # aurora | pdac  (locked test, LOCKED_TEST_PLAN.md)
LD = "data_locked"
def series_meta(fn):
    import gzip
    rows = {}
    for ln in gzip.open(fn, "rt", encoding="utf-8", errors="replace"):
        if ln.startswith("!Sample_"):
            k, *v = ln.rstrip("\n").split("\t"); rows.setdefault(k, []).append([x.strip('"') for x in v])
    return rows
if COH == "aurora":
    pog = pd.read_csv(os.path.join(LD, "GSE209998_AUR_129_UQN.txt.gz"), sep="\t", index_col=0)
    sm = series_meta(os.path.join(LD, "GSE209998_series_matrix.txt.gz"))
    ids = [d for d in sm["!Sample_description"][1]]
    ch = {c.split(": ")[0]: [x.split(": ", 1)[1] for x in col] for col in zip(*sm["!Sample_characteristics_ch1"]) for c in [col[0]]} if False else None
    chars = sm["!Sample_characteristics_ch1"]
    get = lambda key: [next(x.split(": ", 1)[1] for x in col if x.startswith(key + ": ")) for col in zip(*chars)]
    lmeta = pd.DataFrame({"sample": ids, "kind": get("disease"), "site": get("tissue"), "material": sm["!Sample_description"][0]}).set_index("sample")
    lmeta["patient"] = [s.split("-")[1] for s in lmeta.index]
    lmeta["met"] = lmeta["kind"].str.startswith("Metastatic")
    LABEL = ["BRCA"]
else:
    raw = pd.read_csv(os.path.join(LD, "GSE205154_Gene_Level_TPM_Estimates.txt.gz"), sep="\t")
    raw = raw[raw["hgnc_symbol"].notna() & (raw["hgnc_symbol"].astype(str) != "")]
    pog = raw.drop(columns=["ID", "ensembl_gene_id", "gene_biotype", "gene_name"]).groupby("hgnc_symbol").sum()
    sm = series_meta(os.path.join(LD, "GSE205154_series_matrix.txt.gz"))
    chars = sm["!Sample_characteristics_ch1"]
    get = lambda key: [next(x.split(": ", 1)[1] for x in col if x.startswith(key + ": ")) for col in zip(*chars)]
    lmeta = pd.DataFrame({"sample": sm["!Sample_title"][0], "kind": get("tumor type"), "site": get("tissue")}).set_index("sample")
    lmeta["material"] = "FFPE"
    lmeta["patient"] = [s.split("-")[1] for s in lmeta.index]
    lmeta["met"] = lmeta["kind"].str.startswith("Met")
    LABEL = ["PAAD"]
pog = pog[~pog.index.duplicated()]
keep_cols = [c for c in lmeta.index if c in pog.columns]
lmeta = lmeta.loc[keep_cols]; pog = pog[keep_cols]
universe = np.array(sorted(eb.index.intersection(met.index).intersection(toil.index).intersection(pog.index)))
log(f"universe {len(universe)} genes")

Xall = eb.loc[universe].to_numpy(np.float32).T
classes = np.array(sorted(set(ctype[np.isin(code, [1, 3]) & (ctype != "UNKNOWN")])))
cidx = {c: i for i, c in enumerate(classes)}; K = len(classes)
y = np.array([cidx.get(c, -1) for c in ctype])

GROUPS = {"BRCA": ["BRCA"], "PRAD": ["PRAD"], "SARC": ["SARC"], "CHOL": ["CHOL"], "HNSC": ["HNSC"],
          "LUNG": ["LUAD", "LUSC"], "BLCA": ["BLCA"], "SKCM": ["SKCM"], "PAAD": ["PAAD"], "OV": ["OV"],
          "ESCA": ["ESCA"], "COLO": ["COAD", "READ"], "ACC": ["ACC"], "STAD": ["STAD"],
          "KDNY": ["KIRC", "KIRP", "KICH"], "HCC": ["LIHC"], "GBM": ["GBM", "LGG"], "THYM": ["THYM"],
          "THCA": ["THCA"], "TGCT": ["TGCT"]}
mclin["prep"] = np.where(mclin.index.str.contains("-poly-"), "polyA", "capture")
mk = mclin[mclin["cohort"].isin(GROUPS)].sort_values("prep", ascending=False)
mk = mk[~mk["sample_source"].duplicated()]                      # one biopsy per patient (poly-A first)
met_ids = mk.index.to_numpy(); nmet = len(met_ids)
met_mask = np.zeros((nmet, K), bool)
for i, coh in enumerate(mk["cohort"]):
    for c in GROUPS[coh]:
        met_mask[i, cidx[c]] = True
met_coh = mk["cohort"].to_numpy(); met_site = mk["biopsy_tissue"].fillna("NA").to_numpy()
met_tc = pd.to_numeric(mk["tc"], errors="coerce").to_numpy()
log(f"MET500: {nmet} patients")

# ================================================================== splits (identical to runs 2 and 3)
primary = np.isin(code, [1, 3]) & (y >= 0)
pp = {}
for p_, c_ in zip(patient[primary], ctype[primary]):
    pp.setdefault(p_, c_)
pats, pct = np.array(list(pp)), np.array(list(pp.values()))
tr_p, rest_p, _, rest_c = train_test_split(pats, pct, test_size=0.4, stratify=pct, random_state=SEED)
cal_p, te_p = train_test_split(rest_p, test_size=0.5, stratify=rest_c, random_state=SEED)
split = np.full(len(y), "none", dtype=object)
split[primary & np.isin(patient, tr_p)] = "train"
split[primary & np.isin(patient, cal_p)] = "cal"
split[primary & np.isin(patient, te_p)] = "test"
seen = np.isin(patient, np.concatenate([tr_p, cal_p]))
split[np.isin(code, [6, 7]) & (y >= 0) & ~seen] = "met_unseen"
normal = code == 11
npats = np.unique(patient[normal])
dev_p = rng.choice(npats, size=len(npats) // 2, replace=False)
split[normal & np.isin(patient, dev_p)] = "normal_dev"
split[normal & ~np.isin(patient, dev_p)] = "normal_test"
M = {g: split == g for g in ("train", "cal", "test", "met_unseen", "normal_dev", "normal_test")}
# early-stopping validation: 10% of training patients (never used for calibration or testing)
tr_pats_sorted = np.unique(patient[M["train"]])
va_p = np.random.default_rng(1000 + SEED).choice(tr_pats_sorted, size=len(tr_pats_sorted) // 10, replace=False)
fit = M["train"] & ~np.isin(patient, va_p); val = M["train"] & np.isin(patient, va_p)

gsel = np.sort(np.argsort(-Xall[M["train"]].var(0))[:NG]); genes = universe[gsel]
X = Xall[:, gsel]
F = TL.rank_rows(X)
Fmet = TL.rank_rows(met.loc[genes, met_ids].to_numpy(np.float32).T)

# Toil: TCGA test tumours, TCGA normals of normal-test patients, GTEx, TARGET
tcols = np.array(toil.columns); T = toil.loc[genes].to_numpy(np.float32).T
st = tph.reindex(tcols)["_study"].to_numpy(); tsite = tph.reindex(tcols)["_primary_site"].fillna("NA").to_numpy()
tdet = tph.reindex(tcols)["detailed_category"].fillna("NA").to_numpy()
tpat = np.array([c[:12] for c in tcols]); tcode = np.array([c[13:15] if c.startswith("TCGA") else "" for c in tcols])
pat2y = dict(zip(patient[M["test"]], y[M["test"]]))
toil_te = np.array([(s == "TCGA") and (p_ in pat2y) and (c_ in ("01", "03")) for s, p_, c_ in zip(st, tpat, tcode)])
toil_te_y = np.array([pat2y[p_] for p_ in tpat[toil_te]])
ntest_pats = set(patient[M["normal_test"]])
toil_norm = np.array([(s == "TCGA") and (p_ in ntest_pats) and (c_ == "11") for s, p_, c_ in zip(st, tpat, tcode)])
cellline = np.array([str(d).startswith("Cells - ") for d in tdet])   # K-562 (listed as bone marrow), fibroblasts, EBV lymphocytes
gtex = (st == "GTEX") & ~cellline; gtex_cells = (st == "GTEX") & cellline
donor = np.array(["-".join(c.split("-")[:2]) if c.startswith("GTEX") else "" for c in tcols])
gd = np.unique(donor[gtex]); aug_d = set(np.random.default_rng(2000 + SEED).choice(gd, size=len(gd) // 2, replace=False))
gtex_aug = gtex & np.isin(donor, list(aug_d)); gtex_eval = gtex & ~gtex_aug
target = st == "TARGET"
FT = TL.rank_rows(T)
log(f"Toil: TCGA test {toil_te.sum()}, TCGA normals {toil_norm.sum()}, GTEx aug {gtex_aug.sum()} / eval {gtex_eval.sum()}, TARGET {target.sum()}")

# ------------------------------------------------------------------ GTEx in EB++ units (per-gene quantile map
# fitted on TRAINING patients that appear in both pipelines), for in-silico admixture
eb15 = np.array([s[:15] for s in samples]); tix = {c: i for i, c in enumerate(tcols)}
pairs = [(i, tix[eb15[i]]) for i in np.where(M["train"])[0] if eb15[i] in tix]
pi_e = np.array([a for a, _ in pairs]); pi_t = np.array([b for _, b in pairs])
qs = np.linspace(0, 1, 201)
Qe = np.quantile(X[pi_e], qs, axis=0); Qt = np.quantile(T[pi_t], qs, axis=0)


def to_eb(A):
    out = np.empty_like(A)
    for j in range(A.shape[1]):
        out[:, j] = np.interp(A[:, j], Qt[:, j], Qe[:, j])
    return out


SITES = ["Liver", "Spleen", "Blood", "Adipose Tissue", "Muscle", "Lung", "Skin", "Brain"]   # GTEx has no normal bone marrow
lin = lambda A: np.maximum(np.power(2.0, A) - 1, 0).astype(np.float32)
G_aug_eb = to_eb(T[gtex_aug])
pool_generic = lin(G_aug_eb)
pool_site = lin(G_aug_eb[np.isin(tsite[gtex_aug], SITES)])
pool_tcga = lin(X[M["normal_dev"]])
lin_fit = lin(X[fit])
log(f"admixture pools: {len(pairs)} matched training pairs; site pool {len(pool_site)}, generic {len(pool_generic)}, TCGA normals {len(pool_tcga)}")

R = {"seed": SEED, "K": int(K), "classes": classes.tolist(), "met500_patients": int(nmet), "models": {},
     "sizes": {g: int(m.sum()) for g, m in M.items()},
     "toil": {"tcga_test": int(toil_te.sum()), "tcga_normals": int(toil_norm.sum()), "gtex_eval": int(gtex_eval.sum()),
              "target": int(target.sum())}}

mu = F[fit].mean(0).astype(np.float32); sd = (F[fit].std(0) + 1e-6).astype(np.float32)
Ffit, yfit, Fval, yval = F[fit], y[fit], F[val], y[val]

# ================================================================== locked cohort
lmask = np.zeros((len(lmeta), K), bool)
for c in LABEL:
    lmask[:, cidx[c]] = True
lmet = lmeta["met"].to_numpy(); lsite = lmeta["site"].astype(str).to_numpy(); lpat = lmeta["patient"].to_numpy()
Fpog = TL.rank_rows(pog.loc[genes].to_numpy(np.float32).T)
log(f"{COH}: {len(lmeta)} samples ({lmet.sum()} metastases, {lmeta['patient'].nunique()} patients); universe {len(universe)} genes")
R["cohort"] = {"name": COH, "n": int(len(lmeta)), "metastases": int(lmet.sum()), "patients": int(lmeta["patient"].nunique()),
               "n_universe": int(len(universe)), "sites": lmeta["site"].value_counts().to_dict()}

SETS = {"cal": F[M["cal"]], "test": F[M["test"]], "met500": Fmet, "pog": Fpog}
PROB, LOGIT = {}, {}


def tr(name, mode="plain", s=0, **kw):
    m = TL.train(TL.MLP(NG, K, mu, sd), Ffit, yfit, Fval, yval, K, seed=1000 * SEED + s, mode=mode, mu=mu, epochs=EPOCHS, log=log, **kw)
    PROB[name] = {k: TL.softmax(TL.logits(m, v)) for k, v in SETS.items()}


Z = lambda A: (A - mu) / sd
lr_ = LogisticRegression(C=0.05, max_iter=3000).fit(Z(F[M["train"]]), y[M["train"]])
PROB["logreg"] = {k: lr_.predict_proba(Z(v)) for k, v in SETS.items()}
site_ = lambda mix: dict(lin=lin_fit, pool=pool_site, p=0.5, lo=0.3, hi=1.0, mixup=mix)
gen_ = dict(lin=lin_fit, pool=pool_generic, p=0.5, lo=0.3, hi=1.0, mixup=False)
for j in range(5):
    tr(f"mlp_e{j}", s=j)
tr("mixup", "mixup", mix_alpha=0.4)
tr("admix_generic", "admix", admix=gen_)
for j in range(5):
    tr(f"prop_e{j}", "admix", s=j, admix=site_(True))
for nm, mem in (("ens_mlp", [f"mlp_e{j}" for j in range(5)]), ("proposed", [f"prop_e{j}" for j in range(5)])):
    PROB[nm] = {k: np.mean([PROB[m_][k] for m_ in mem], 0) for k in SETS}
PROB["mlp"] = PROB["mlp_e0"]
log("models trained")
oe = LogisticRegression(C=0.05, max_iter=3000, class_weight="balanced").fit(
    np.vstack([Z(F[M["train"]]), Z(F[M["normal_dev"]])]), np.r_[np.zeros(M["train"].sum()), np.ones(M["normal_dev"].sum())])
OE = {k: oe.predict_proba(Z(v))[:, 1] for k, v in SETS.items()}
oe_thr = np.quantile(OE["cal"], 0.95)
yc = y[M["cal"]]
top1 = lambda P, Tm: Tm[np.arange(len(P)), P.argmax(1)]


def stats(S, Tm):
    sz = S.sum(1); hit = (S & Tm).any(1)
    return {"coverage": float(hit.mean()), "size": float(sz.mean()), "empty": float((sz == 0).mean()),
            "wrong_single": float(((sz == 1) & ~hit).mean()), "n": int(len(sz))}


EVAL = ["logreg", "mlp", "ens_mlp", "mixup", "admix_generic", "proposed"]
R["models"] = {}
R["per_sample"] = {"sample": lmeta.index.tolist(), "patient": lpat.tolist(), "site": lsite.tolist(), "met": lmet.astype(int).tolist()}
liver = np.array([s.lower() == "liver" for s in lsite])
for nm in EVAL:
    P = PROB[nm]; Pp = P["pog"]
    c = top1(Pp, lmask); S = sets_for("LAC", P["cal"], yc, Pp, ALPHA)
    sz = S.sum(1); hit = (S & lmask).any(1); ce = (sz == 1) & ~hit
    o = {"acc_test": float((P["test"].argmax(1) == y[M["test"]]).mean()), "acc_met500": float(top1(P["met500"], met_mask).mean()),
         "acc_all": float(c.mean()), "acc_met": float(c[lmet].mean()), "acc_primary": float(c[~lmet].mean()) if (~lmet).any() else None,
         "LAC_met": stats(S[lmet], lmask[lmet]), "LAC_primary": stats(S[~lmet], lmask[~lmet]) if (~lmet).any() else None,
         "acc_met_liver": float(c[lmet & liver].mean()) if (lmet & liver).any() else None,
         "acc_met_nonliver": float(c[lmet & ~liver].mean()) if (lmet & ~liver).any() else None,
         "conf_err_met_liver": float(ce[lmet & liver].mean()) if (lmet & liver).any() else None,
         "conf_err_met_nonliver": float(ce[lmet & ~liver].mean()) if (lmet & ~liver).any() else None,
         "by_site": {s_: {"n": int((lsite == s_).sum()), "acc": float(c[lsite == s_].mean()), "conf_err": float(ce[lsite == s_].mean())} for s_ in np.unique(lsite)},
         "pred_classes_met": pd.Series(classes[Pp[lmet].argmax(1)]).value_counts().head(6).to_dict(),
         "gate_flag": float((OE["pog"] > oe_thr).mean()) if nm == "logreg" else None}
    R["models"][nm] = o
    R["per_sample"][nm] = {"correct": c.astype(int).tolist(), "conf_err": ce.astype(int).tolist()}
    log(f"{nm:14s} TCGA {o['acc_test']:.3f} | {COH} met {o['acc_met']:.3f} (liver {o['acc_met_liver']}) primary {o['acc_primary']} "
        f"conf.err met {o['LAC_met']['wrong_single']:.3f}")
json.dump(R, open(OUT, "w"), indent=1, default=float)
log("saved", OUT)
