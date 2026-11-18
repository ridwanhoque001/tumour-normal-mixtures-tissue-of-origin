"""B2: site-conditional (Mondrian) calibration on MET500, exploratory. See RUN16_PLAN.md."""
import json, sys, glob, hashlib, numpy as np
from cp_lib import qhat
ALPHA = 0.10; NB = 2000; NMIN = 20; NSITE = 15
MODELS = ("ens_mlp", "admix_generic", "proposed")

def fold_of(p): return int(hashlib.md5(str(p).encode()).hexdigest(), 16) % 5

def one_seed(path):
    r = json.load(open(path)); m = r["met500"]
    site = np.array(m["site"]); pat = np.array(m["patient"]); mask = np.array(m["true_mask"]).astype(bool)
    cnt = {s: (site == s).sum() for s in set(site)}
    site = np.array([s if cnt[s] >= NSITE else "other" for s in site])
    fold = np.array([fold_of(p) for p in pat]); yc = np.array(m["cal_y"]); out = {}
    for nm in MODELS:
        P = np.array(m[nm]["prob"]); Pc = np.array(m[nm]["cal_prob"])
        score_true = 1 - np.where(mask, P, -1).max(1)          # score on best acceptable class
        q0 = qhat(1 - Pc[np.arange(len(yc)), yc], ALPHA)
        res = {k: dict(hit=np.zeros(len(P), bool), size=np.zeros(len(P)), ce=np.zeros(len(P), bool)) for k in ("M0", "M1", "M2")}
        for f in range(5):
            te = fold == f; tr = ~te
            q1 = qhat(score_true[tr], ALPHA)
            for k in ("M0", "M1", "M2"):
                for i in np.where(te)[0]:
                    if k == "M0": q = q0
                    elif k == "M1": q = q1
                    else:
                        g = tr & (site == site[i]); q = qhat(score_true[g], ALPHA) if g.sum() >= NMIN else q1
                    S = P[i] >= 1 - q
                    h = bool((S & mask[i]).any()); res[k]["hit"][i] = h
                    res[k]["size"][i] = S.sum(); res[k]["ce"][i] = (S.sum() == 1) and not h
        out[nm] = res
    return out, site, pat

def summ(res, site, idx=None):
    idx = np.arange(len(site)) if idx is None else idx
    return dict(cov=res["hit"][idx].mean(), size=res["size"][idx].mean(), ce=res["ce"][idx].mean())

if __name__ == "__main__":
    files = sorted(glob.glob("run16/seed*.json")); allres = {}
    rng = np.random.default_rng(0); table = {}
    for fp in files:
        out, site, pat = one_seed(fp); s = fp.split("seed")[-1][:-5]
        sites = [x for x in sorted(set(site)) if (site == x).sum() >= NSITE]
        for nm in MODELS:
            for k in ("M0", "M1", "M2"):
                d = summ(out[nm][k], site)
                d["worst_site_cov"] = min(out[nm][k]["hit"][site == x].mean() for x in sites)
                d["by_site"] = {x: float(out[nm][k]["hit"][site == x].mean()) for x in sites}
                table[f"seed{s}/{nm}/{k}"] = d
        # patient bootstrap of M2-M0 and M2-M1 (pooled over seeds later by averaging)
        up = np.unique(pat); idx_by = {p: np.where(pat == p)[0] for p in up}
        for nm in MODELS:
            for ref in ("M0", "M1"):
                diffs = {"cov": [], "size": [], "ce": []}
                for _ in range(NB):
                    ii = np.concatenate([idx_by[p] for p in rng.choice(up, len(up))])
                    a, b = summ(out[nm]["M2"], site, ii), summ(out[nm][ref], site, ii)
                    for q in diffs: diffs[q].append(a[q] - b[q])
                table[f"seed{s}/{nm}/M2-{ref}"] = {q: [float(np.mean(v)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for q, v in diffs.items()}
    json.dump(table, open("run16/b2_results.json", "w"), indent=1, default=float)
    for nm in MODELS:
        print(nm)
        for k in ("M0", "M1", "M2"):
            v = [table[x] for x in table if x.endswith(f"/{nm}/{k}")]
            print(f"  {k}: cov {np.mean([d['cov'] for d in v]):.3f} size {np.mean([d['size'] for d in v]):.2f} CE {np.mean([d['ce'] for d in v]):.3f} worst-site {np.mean([d['worst_site_cov'] for d in v]):.3f}  (n seeds {len(v)})")
