"""Run 14 (from run 9; model code unchanged; cohort loading and per-sample outputs only).
Run 7: second external cohort (POG570, BC Cancer) for the key models; shares data code with runs 4 to 6.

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

usage: python run19_seed.py DATA_DIR SAMPLE_INFO SEED OUT.json [quick]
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
COH = os.environ["COHORT"]                      # run 14 cohorts (LIVER_LOCKED_PLAN.md)
LD = "data_locked14"
pog = pd.read_parquet(os.path.join(LD, f"{COH}_expr.parquet"))
lmeta = pd.read_csv(os.path.join(LD, f"{COH}_meta.csv"), dtype=str).set_index("sample")
lmeta["met"] = lmeta["kind"].eq("met")
LABELMAP = {"COLO": ["COAD", "READ"], "PRAD": ["PRAD"]}
LABEL = LABELMAP[lmeta["label"].iloc[0]]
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
if os.environ.get("DRYRUN"):
    sys.exit(0)

R = {"seed": SEED, "K": int(K), "classes": classes.tolist(), "met500_patients": int(nmet), "models": {},
     "sizes": {g: int(m.sum()) for g, m in M.items()},
     "toil": {"tcga_test": int(toil_te.sum()), "tcga_normals": int(toil_norm.sum()), "gtex_eval": int(gtex_eval.sum()),
              "target": int(target.sum())}}

mu = F[fit].mean(0).astype(np.float32); sd = (F[fit].std(0) + 1e-6).astype(np.float32)
Ffit, yfit, Fval, yval = F[fit], y[fit], F[val], y[val]

# ================================================================== run 19: baselines on the locked cohorts
lmet = lmeta["met"].to_numpy(); lsite = lmeta["site"].astype(str).to_numpy(); lpat = lmeta["patient"].to_numpy()
Fpog = TL.rank_rows(pog.loc[genes].to_numpy(np.float32).T)
liver = np.array([s_.lower() == "liver" for s_ in lsite]); sel = lmet & liver
mliv = np.array([s_ == "liver" for s_ in met_site])
iL = cidx["LIHC"]
SETS = {"test": F[M["test"]], "cal": F[M["cal"]], "met500": Fmet, "coh": Fpog}
# ---- run 21: simulated calibration mixtures (gtex_eval donors, never used for augmentation)
G_ev_eb = to_eb(T[gtex_eval]); gte = tsite[gtex_eval]
lin_cal = lin(X[M["cal"]]); ycal0 = y[M["cal"]]
rs = np.random.default_rng(5000 + SEED); NDRAW = 6
ti_ = rs.integers(0, len(SITES), size=(len(lin_cal), NDRAW)); af = rs.uniform(0.3, 1.0, size=(len(lin_cal), NDRAW)).astype(np.float32)
pools = {t: lin(G_ev_eb[gte == t]) for t in SITES}
simF = []; sim_y = []; sim_t = []; sim_a = []
for d_ in range(NDRAW):
    nn_ = np.stack([pools[SITES[t]][rs.integers(0, len(pools[SITES[t]]))] for t in ti_[:, d_]])
    simF.append(TL.rank_rows(af[:, d_:d_ + 1] * lin_cal + (1 - af[:, d_:d_ + 1]) * nn_)); sim_y.append(ycal0); sim_t.append(ti_[:, d_]); sim_a.append(1 - af[:, d_])
simF = np.vstack(simF); sim_y = np.concatenate(sim_y); sim_t = np.concatenate(sim_t); sim_a = np.concatenate(sim_a)
SETS["sim"] = simF
log(f"simulated calibration mixtures: {len(simF)}")
PROB = {}
def tr(mode="plain", s=0, K_=K, Ff=None, yf=None, **kw):
    Ff = Ffit if Ff is None else Ff; yf = yfit if yf is None else yf
    return TL.train(TL.MLP(NG, K_, mu, sd), Ff, yf, Fval, yval, K_, seed=1000 * SEED + s, mode=mode, mu=mu, epochs=EPOCHS, log=log, **kw)
def ens(ms, K_=K):
    return {k: np.mean([TL.softmax(TL.logits(m, v))[:, :K] / TL.softmax(TL.logits(m, v))[:, :K].sum(1, keepdims=True) for m in ms], 0) for k, v in SETS.items()}
site_ = dict(lin=lin_fit, pool=pool_site, p=0.5, lo=0.3, hi=1.0, mixup=True)
gen_ = dict(lin=lin_fit, pool=pool_generic, p=0.5, lo=0.3, hi=1.0, mixup=False)
PLAIN_MS = [tr(s=j) for j in range(5)]
PROB["ens_mlp"] = ens(PLAIN_MS)
PROB["proposed"] = ens([tr("admix", s=j, admix=site_) for j in range(5)])
log("MLPs trained")
gt = tsite[gtex_aug]
Lfit = lin(X[fit]); cent = np.stack([Lfit[yfit == k].mean(0) for k in range(K)])
def zr(A):
    A = A - A.mean(1, keepdims=True); return A / (np.linalg.norm(A, axis=1, keepdims=True) + 1e-9)
AG = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
def make_cr(tissues):
    out = [zr(TL.rank_rows(cent))]
    for t in tissues:
        nc = lin(G_aug_eb[gt == t]).mean(0)
        out += [zr(TL.rank_rows((1 - a) * cent + a * nc)) for a in AG[1:]]
    return out
CRS = {"ncc": [zr(TL.rank_rows(cent))], "ncc_contam": make_cr(["Liver"]), "ncc_site": make_cr(SITES)}
def ncc_scores(Fx, CR):
    Z_ = zr(Fx); return np.max(np.stack([Z_ @ C.T for C in CR]), 0)
def comp_est(Fx):
    Z_ = zr(Fx); best = np.stack([(Z_ @ C.T).max(1) for C in CRS["ncc_site"]], 1).argmax(1)
    tis = np.where(best == 0, -1, (best - 1) // (len(AG) - 1)); fr = np.where(best == 0, 0.0, np.array(AG[1:])[(np.maximum(best, 1) - 1) % (len(AG) - 1)])
    return tis, fr
COMP = {k: comp_est(v) for k, v in SETS.items()}
for nm, CR in CRS.items():
    S_ = {k: ncc_scores(v, CR) for k, v in SETS.items()}
    Sc = S_["cal"].astype(np.float64); yc_ = y[M["cal"]]
    def nll(T_):
        Z = Sc / T_; Z = Z - Z.max(1, keepdims=True); return float(-(Z[np.arange(len(yc_)), yc_] - np.log(np.exp(Z).sum(1))).mean())
    grid = np.exp(np.linspace(np.log(1e-3), 0, 200)); Tm = float(grid[np.argmin([nll(t) for t in grid])])
    PROB[nm] = {k: TL.softmax(v, Tm) for k, v in S_.items()}
    log(nm, "temperature", round(Tm, 4))
PROB["hybrid"] = {k: 0.5 * PROB["proposed"][k] + 0.5 * PROB["ncc_site"][k] for k in SETS}
lmask0 = np.zeros((len(lmeta), K), bool)
for c in LABEL: lmask0[:, cidx[c]] = True
np.savez_compressed(OUT.replace(".json", ".npz"), **{f"{nm}__{k}": v.astype(np.float32) for nm, P in PROB.items() for k, v in P.items()},
                    **{f"comp_t__{k}": v[0].astype(np.int16) for k, v in COMP.items()}, **{f"comp_f__{k}": v[1].astype(np.float32) for k, v in COMP.items()},
                    y_test=y[M["test"]], y_cal=y[M["cal"]], y_sim=sim_y, sim_t=sim_t, sim_a=sim_a, met_mask=met_mask, met_site=met_site,
                    coh_sel=sel, coh_lmask=lmask0, coh_patient=lpat, classes=np.array(classes), sites=np.array(SITES))
# merge COAD and READ into one class for conformal sets (Amendment 1)
iC, iR = cidx["COAD"], cidx["READ"]; keepc = [j for j in range(K) if j != iR]
def mg(P):
    P = P.copy(); P[:, iC] += P[:, iR]; return P[:, keepc]
def mgy(yv): return np.array([keepc.index(iC if v == iR else v) for v in yv])
def mgmask(Mk):
    Mk = Mk.copy(); Mk[:, iC] |= Mk[:, iR]; return Mk[:, keepc]
PROB = {nm: {k: mg(v) for k, v in P.items()} for nm, P in PROB.items()}
y = y.copy(); y[y == iR] = iC; y = np.array([keepc.index(v) if v >= 0 else -1 for v in y])
met_mask = mgmask(met_mask); iL = keepc.index(iL)
lmask = np.zeros((len(lmeta), K), bool)
for c in LABEL: lmask[:, cidx[c]] = True
lmask = mgmask(lmask)
R["cohort"] = {"name": COH, "n_liver_met": int(sel.sum()), "patients": lpat[sel].tolist()}
R["met500_site"] = met_site.tolist(); R["models"] = {}
yc = y[M["cal"]]; yt = y[M["test"]]; ys = np.array([keepc.index(iC if v == iR else v) for v in sim_y])
def bin_of(t, f):
    fb = np.where(f == 0, 0, np.where(f <= 0.2, 1, np.where(f <= 0.4, 2, 3)))
    return np.where(t < 0, -1, t * 10 + fb), t
R["comp_coh_liver_frac"] = float(np.mean(np.array(SITES)[np.maximum(COMP["coh"][0], 0)][sel] == "Liver"))
R["comp_coh_normal_frac"] = COMP["coh"][1][sel].tolist(); R["comp_sim_true"] = [float(np.corrcoef(sim_a, COMP["sim"][1])[0, 1])]
R["comp_sim_tissue_acc"] = float(np.mean(COMP["sim"][0] == sim_t))
bc_cal, tc_cal = bin_of(*COMP["cal"]); bc_sim, tc_sim = bin_of(*COMP["sim"])
for nm in ["ens_mlp", "proposed", "ncc_site", "hybrid"]:
    P = PROB[nm]
    s0 = 1 - P["cal"][np.arange(len(yc)), yc]; s1 = 1 - P["sim"][np.arange(len(ys)), ys]
    q0 = qhat(s0, ALPHA); sall = np.r_[s0, s1]; q2 = qhat(sall, ALPHA); ball = np.r_[bc_cal, bc_sim]; tall = np.r_[tc_cal, tc_sim]
    qb = {b: qhat(sall[ball == b], ALPHA) for b in np.unique(ball) if (ball == b).sum() >= 100}
    qt = {t: qhat(sall[tall == t], ALPHA) for t in np.unique(tall) if (tall == t).sum() >= 100}
    R["models"][nm] = {}
    for k, Pk in (("test", P["test"]), ("met500", P["met500"]), ("coh", P["coh"])):
        bb, tt = bin_of(*COMP[k])
        q3 = np.array([qb.get(b_, qt.get(t_, q2)) for b_, t_ in zip(bb, tt)])
        pc = Pk.argmax(1)
        if k == "test": corr = pc == yt; Lm = np.zeros_like(Pk, bool); Lm[np.arange(len(yt)), yt] = True
        elif k == "met500": corr = met_mask[np.arange(len(pc)), pc]; Lm = met_mask
        else: corr = lmask[np.arange(len(pc)), pc]; Lm = lmask
        m_ = sel if k == "coh" else np.ones(len(pc), bool)
        out = {"correct": corr[m_].astype(int).tolist()}
        S0 = Pk >= 1 - q0; S1 = S0.copy(); S1[np.arange(len(pc)), pc] = True
        for vn, S in (("C0", S0), ("C1", S1), ("C2", Pk >= 1 - q2), ("C3", Pk >= (1 - q3)[:, None])):
            out[vn] = {"cover": (S & Lm).any(1)[m_].astype(int).tolist(), "size": S.sum(1)[m_].astype(int).tolist(),
                       "conf_err": ((S.sum(1) == 1) & ~corr)[m_].astype(int).tolist()}
        R["models"][nm][k] = out
    o = R["models"][nm]
    log(nm, " | ".join(f"{v}: coh cov {np.mean(o['coh'][v]['cover']):.2f} size {np.mean(o['coh'][v]['size']):.2f}, M500 cov {np.mean(o['met500'][v]['cover']):.2f} size {np.mean(o['met500'][v]['size']):.2f}, TCGA cov {np.mean(o['test'][v]['cover']):.2f}" for v in ("C0", "C1", "C2", "C3")))
log("composition: sim corr(true, est normal frac)", R["comp_sim_true"], "tissue acc", R["comp_sim_tissue_acc"], "coh est liver", R["comp_coh_liver_frac"])
json.dump(R, open(OUT, "w"), default=float)
log("saved", OUT)

# ================================================================== run 25: expression-matched mechanism control (RUN25_PLAN.md, part B)
if os.environ.get("MECH"):
    def pl(Fx): return np.mean([TL.softmax(TL.logits(m, Fx))[:, :K] for m in PLAIN_MS], 0)
    gr = np.random.default_rng(42 + SEED); iLc = cidx["LIHC"]
    lin_te = lin(X[M["test"]]); yte0 = np.array([cidx.get(c, -1) for c in ctype])[M["test"]]
    nonl = np.where(yte0 != iLc)[0]
    liver_eval = lin(to_eb(T[gtex_eval & (tsite == "Liver")]))
    nidx = gr.integers(0, len(liver_eval), size=len(lin_te))
    MIX = {f: TL.rank_rows((1 - f) * lin_te + f * liver_eval[nidx]) for f in (0.3, 0.5)}
    FTr = FT[gtex_aug]; st_ = tsite[gtex_aug]
    tis = [t for t in np.unique(st_) if (st_ == t).sum() >= 10]
    mr = np.stack([FTr[st_ == t].mean(0) for t in tis]); li = tis.index("Liver")
    spec = mr[li] - np.max(np.delete(mr, li, 0), 0); order = np.argsort(-spec)
    lexp = mr[li]                                   # mean within-sample rank in GTEx liver (training donors)
    texp = F[fit].mean(0)                           # mean within-sample rank in training tumours
    sub = gr.choice(nonl, size=300, replace=False)
    ir = np.random.default_rng(9000 + SEED)
    def matched(Lset, key, n=100):
        # random sets outside L200, each gene drawn from the same decile of `key` as one gene of Lset
        pool = np.setdiff1d(np.arange(NG), order[:200]); dec = np.searchsorted(np.quantile(key, np.linspace(0, 1, 11)[1:-1]), key)
        out = []
        for _ in range(n):
            g = []
            for j in Lset:
                cand = np.setdiff1d(pool[dec[pool] == dec[j]], g)
                if len(cand) == 0: cand = np.setdiff1d(pool, g)
                g.append(ir.choice(cand))
            out.append(np.array(g))
        return out
    MR = {"seed": SEED, "cohort_universe": COH, "neutral": {}, "liver_rank_L": {}, "liver_rank_ctrl": {}}
    for K_ in (50, 100, 200):
        Lset = order[:K_]
        ctrl = {"random": [ir.choice(NG, K_, replace=False) for _ in range(100)],
                "liver_expr_matched": matched(Lset, lexp), "tumour_expr_matched": matched(Lset, texp)}
        MR["liver_rank_L"][K_] = float(lexp[Lset].mean())
        MR["liver_rank_ctrl"][K_] = {c: float(np.mean([lexp[g].mean() for g in v])) for c, v in ctrl.items()}
        for f in (0.3, 0.5):
            Z0 = MIX[f][sub]
            full = float((pl(Z0).argmax(1) == iLc).mean())
            def neut(g):
                Z_ = Z0.copy(); Z_[:, g] = mu[g]; return float((pl(Z_).argmax(1) == iLc).mean())
            MR["neutral"][f"L{K_}_f{f}"] = {"full": full, "liver_set": neut(Lset), **{c: [neut(g) for g in v] for c, v in ctrl.items()}}
        d = MR["neutral"][f"L{K_}_f0.3"]
        log(f"mech L{K_} f=0.3: full {d['full']:.3f} liver {d['liver_set']:.3f} random {np.mean(d['random']):.3f} "
            f"liver-matched {np.mean(d['liver_expr_matched']):.3f} tumour-matched {np.mean(d['tumour_expr_matched']):.3f}")
    json.dump(MR, open(OUT.replace(".json", "_mech.json"), "w"), default=float)
