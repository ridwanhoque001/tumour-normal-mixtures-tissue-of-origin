"""Run 14 aggregation, as fixed in LIVER_LOCKED_PLAN.md.

Per sample: average each 0/1 outcome over seeds 0 to 4. Per patient: average over that patient's samples.
Paired patient bootstrap (10,000 resamples), stratified by study for pooled estimates; 95% percentile
intervals; two-sided bootstrap P. Primary: false LIHC calls in CRC liver metastases, proposed vs ens_mlp.
usage: python aggregate14.py run14 OUT.json
"""
import sys, json, glob, os
import numpy as np, pandas as pd

RD, OUT = sys.argv[1], sys.argv[2]
MODELS = ["logreg", "mlp", "ens_mlp", "mixup", "admix_generic", "proposed"]
OUTCOMES = ["lihc", "hep", "correct", "conf_err"]
B = 10000
rng = np.random.default_rng(14)


def load(coh):
    files = sorted(glob.glob(os.path.join(RD, f"{coh}_seed[0-4].json")))
    if len(files) != 5:
        raise SystemExit(f"{coh}: expected 5 seeds, found {len(files)}")
    frames = []
    for f in files:
        r = json.load(open(f)); ps = r["per_sample"]
        base = pd.DataFrame({k: ps[k] for k in ("sample", "patient", "site", "kind")})
        for m in MODELS:
            for o in OUTCOMES:
                base[f"{m}|{o}"] = ps[m][o]
        base["seed"] = r["seed"]; frames.append(base)
    d = pd.concat(frames)
    num = [c for c in d.columns if "|" in c]
    s = d.groupby(["sample", "patient", "site", "kind"], as_index=False)[num].mean()
    s["cohort"] = coh
    return s


def patient_level(s):
    num = [c for c in s.columns if "|" in c]
    return s.groupby(["cohort", "patient"], as_index=False)[num].mean()


def boot(p, col_a, col_b=None):
    """Mean of col_a (or paired difference a - b) with study-stratified patient bootstrap."""
    v = p[col_a].to_numpy() - (p[col_b].to_numpy() if col_b else 0)
    groups = [np.flatnonzero(p["cohort"].to_numpy() == c) for c in p["cohort"].unique()]
    est = float(v.mean())
    bs = np.empty(B)
    for b in range(B):
        idx = np.concatenate([g[rng.integers(0, len(g), len(g))] for g in groups])
        bs[b] = v[idx].mean()
    lo, hi = np.percentile(bs, [2.5, 97.5])
    out = {"est": est, "lo": float(lo), "hi": float(hi), "n_patients": int(len(v))}
    if col_b:
        pv = 2 * min((bs <= 0).mean(), (bs >= 0).mean())
        out["p"] = float(max(pv, 1.0 / B))
    return out


def block(p):
    res = {}
    for o in OUTCOMES:
        res[o] = {m: boot(p, f"{m}|{o}") for m in MODELS}
        res[o]["proposed_minus_ens_mlp"] = boot(p, f"proposed|{o}", f"ens_mlp|{o}")
        res[o]["proposed_minus_mlp"] = boot(p, f"proposed|{o}", f"mlp|{o}")
    return res


crc = ["crc50760", "crc18549", "crc131418", "crc159216"]
if os.environ.get("EXCLUDE"):           # POST HOC sensitivity (not in the locked plan): drop named cohorts
    crc = [c for c in crc if c not in os.environ["EXCLUDE"].split(",")]
S = {c: load(c) for c in crc + ["prad126078"]}
R = {"plan": "LIVER_LOCKED_PLAN.md", "bootstrap": B, "post_hoc_excluded": os.environ.get("EXCLUDE", "")}

# primary: CRC liver metastases, pooled and per study
liv = pd.concat([S[c][(S[c]["kind"] == "met") & (S[c]["site"] == "liver")] for c in crc])
pl = patient_level(liv)
R["primary_crc_liver_pooled"] = block(pl)
R["primary_crc_liver_by_study"] = {c: block(pl[pl["cohort"] == c]) for c in crc}

# secondary: CRC non-liver metastases; GSE50760 primaries and normal colon; prostate
nl = pd.concat([S[c][(S[c]["kind"] == "met") & (S[c]["site"] != "liver")] for c in crc])
if len(nl):
    R["crc_nonliver_met"] = block(patient_level(nl))
for k in ("primary", "normal"):
    sub = S["crc50760"][S["crc50760"]["kind"] == k]
    R[f"gse50760_{k}"] = block(patient_level(sub))
pr = S["prad126078"]
R["prad_all_met"] = block(patient_level(pr))
R["prad_liver_met"] = block(patient_level(pr[pr["site"] == "liver"]))
R["counts"] = {c: {"samples": int(len(S[c])), "patients": int(S[c]["patient"].nunique()),
                   "liver_met_samples": int(((S[c]["kind"] == "met") & (S[c]["site"] == "liver")).sum())} for c in S}
json.dump(R, open(OUT, "w"), indent=1)
pd.concat(S.values()).to_csv(OUT.replace(".json", "_per_sample.csv"), index=False)
q = R["primary_crc_liver_pooled"]["lihc"]
print("PRIMARY false LIHC, CRC liver mets (patients %d):" % q["ens_mlp"]["n_patients"])
for m in MODELS:
    print(f"  {m:14s} {q[m]['est']:.3f} [{q[m]['lo']:.3f}, {q[m]['hi']:.3f}]")
d = q["proposed_minus_ens_mlp"]; print(f"  proposed - ens_mlp {d['est']:.3f} [{d['lo']:.3f}, {d['hi']:.3f}] P={d['p']:.4f}")
