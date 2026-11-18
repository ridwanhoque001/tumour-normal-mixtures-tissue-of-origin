"""Run 17: controlled mixture grid and liver-marker ablation (see RUN17_PLAN.md). usage: python run17_seed.py DATA_DIR SAMPLE_INFO SEED OUT.json [quick]; env ABLATE=1 retrains without the marker genes."""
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
MARKERS = "ALB APOA1 APOA2 APOA5 APOB APOC1 APOC2 APOC3 APOH APOM SERPINA1 FGA FGB FGG TF AHSG TTR HP ORM1 ORM2 RBP4 TAT CYP2E1".split()
ABLATE = bool(os.environ.get("ABLATE"))
universe = np.array(sorted(eb.index.intersection(met.index).intersection(toil.index)))
if ABLATE:
    universe = np.array([g for g in universe if g not in MARKERS])
log(f"universe {len(universe)} genes, ablate={ABLATE}")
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

# ================================================================== run 17 experiment
mu = F[fit].mean(0).astype(np.float32); sd = (F[fit].std(0) + 1e-6).astype(np.float32)
Ffit, yfit, Fval, yval = F[fit], y[fit], F[val], y[val]
iL = cidx["LIHC"]
SETS = {"cal": F[M["cal"]], "test": F[M["test"]]}
yc, yte = y[M["cal"]], y[M["test"]]
models = {}                       # name -> list of nn modules


def tr(name, mode="plain", s=0, **kw):
    m = TL.train(TL.MLP(NG, K, mu, sd), Ffit, yfit, Fval, yval, K, seed=1000 * SEED + s, mode=mode, mu=mu, epochs=EPOCHS, log=log, **kw)
    return m


site_ = dict(lin=lin_fit, pool=pool_site, p=0.5, lo=0.3, hi=1.0, mixup=True)
gen_ = dict(lin=lin_fit, pool=pool_generic, p=0.5, lo=0.3, hi=1.0, mixup=False)
models["plain_ens"] = [tr("p", s=j) for j in range(5)]
if not ABLATE:
    models["admix_generic"] = [tr("g", "admix", admix=gen_)]
models["proposed"] = [tr("q", "admix", s=j, admix=site_) for j in range(5)]
log("models trained")

# ================================================================== run 18
def probs(name, Fx):
    return np.mean([TL.softmax(TL.logits(m, Fx)) for m in models[name]], 0)
iL = cidx["LIHC"]; gr = np.random.default_rng(42 + SEED)
lin_te = lin(X[M["test"]]); yte = y[M["test"]]; nonl = np.where(yte != iL)[0]
liver_eval = lin(to_eb(T[gtex_eval & (tsite == "Liver")]))
nidx = gr.integers(0, len(liver_eval), size=len(lin_te))
MIX = {f: TL.rank_rows((1 - f) * lin_te + f * liver_eval[nidx]) for f in (0.3, 0.5)}
# liver specificity from training-only GTEx donors, on input features
FTr = FT[gtex_aug]; st = tsite[gtex_aug]
tis = [t for t in np.unique(st) if (st == t).sum() >= 10]
mr = np.stack([FTr[st == t].mean(0) for t in tis]); li = tis.index("Liver")
spec = mr[li] - np.max(np.delete(mr, li, 0), 0); order = np.argsort(-spec)
R = {"seed": SEED, "genes": list(map(str, genes)), "spec": spec.tolist(), "tissues": tis, "attr": {}, "neutral": {}}
sub = gr.choice(nonl, size=300, replace=False)
for nm in ["plain_ens", "proposed"]:
    base = probs(nm, MIX[0.3][sub])[:, iL]; att = np.zeros(NG, np.float32)
    for j in range(NG):
        Z_ = MIX[0.3][sub].copy(); Z_[:, j] = mu[j]; att[j] = float((base - probs(nm, Z_)[:, iL]).mean())
    R["attr"][nm] = att.tolist(); log(f"{nm} attribution done; top5 " + ",".join(genes[np.argsort(-att)[:5]]))
ir = np.random.default_rng(9000 + SEED)
for nm in ["plain_ens", "proposed"]:
    R["neutral"][nm] = {}
    for K_ in (50, 100, 200):
        L = order[:K_]; rest = order[K_:]
        for f in (0.3, 0.5):
            Fx = MIX[f].copy(); full = float((probs(nm, Fx)[nonl].argmax(1) == iL).mean())
            Fx[:, L] = mu[L]; vL = float((probs(nm, Fx)[nonl].argmax(1) == iL).mean())
            rnd = []
            for r in range(100):
                idx = ir.choice(rest, size=K_, replace=False); Fx = MIX[f].copy(); Fx[:, idx] = mu[idx]
                rnd.append(float((probs(nm, Fx)[nonl].argmax(1) == iL).mean()))
            R["neutral"][nm][f"L{K_}_f{f}"] = {"full": full, "liver_set": vL, "random": rnd}
        log(f"{nm} L{K_} f=0.3: full {R['neutral'][nm][f'L{K_}_f0.3']['full']:.3f} liver-set {R['neutral'][nm][f'L{K_}_f0.3']['liver_set']:.3f} random {np.mean(R['neutral'][nm][f'L{K_}_f0.3']['random']):.3f}")
json.dump(R, open(OUT, "w"))
log("saved", OUT)
