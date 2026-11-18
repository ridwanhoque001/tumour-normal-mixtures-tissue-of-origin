"""Run 15 aggregation as fixed in RUN15_PLAN.md. usage: python aggregate15.py run15 OUT.json"""
import sys, json, glob
import numpy as np, pandas as pd
RD, OUT = sys.argv[1], sys.argv[2]
MODELS = ["logreg", "mlp", "ens_mlp", "mixup", "admix_generic", "proposed"]
B = 10000; rng = np.random.default_rng(15)
files = sorted(glob.glob(f"{RD}/seed[0-4].json")); assert len(files) == 5, len(files)
rs = [json.load(open(f)) for f in files]
m0 = rs[0]["met500"]
d = pd.DataFrame({k: m0[k] for k in ("sample", "cohort", "site", "tc", "patient")})
for m in MODELS:
    for o in ("correct", "hit", "set_size", "conf_err"):
        d[f"{m}|{o}"] = np.mean([r["met500"][m][o] for r in rs], axis=0)
d["tc"] = pd.to_numeric(d["tc"], errors="coerce")
d.to_csv(OUT.replace(".json", "_per_patient.csv"), index=False)
R = {"n_patients": int(len(d)), "n_missing_tc": int(d["tc"].isna().sum())}

def slope(df, col):
    x = df["tc"].to_numpy() * 10; y = df[col].to_numpy(); x = x - x.mean()
    return float((x * (y - y.mean())).sum() / (x * x).sum())

def boot(df, fn, n=B):
    out = np.empty(n); N = len(df)
    for b in range(n):
        out[b] = fn(df.iloc[rng.integers(0, N, N)])
    return out

t = d.dropna(subset=["tc"]).reset_index(drop=True)
bins = pd.cut(t["tc"], [0, .4, .6, .8, 1.01], right=False, labels=["<0.4", "0.4-0.6", "0.6-0.8", ">=0.8"])
R["A1_by_bin"] = {m: {str(b): {"n": int((bins == b).sum()), "conf_err": float(t.loc[bins == b, f"{m}|conf_err"].mean()),
                                  "top1": float(t.loc[bins == b, f"{m}|correct"].mean()), "hit": float(t.loc[bins == b, f"{m}|hit"].mean())}
                          for b in bins.cat.categories} for m in ("ens_mlp", "admix_generic", "proposed")}
R["A2_slope_conf_err_per_0.1tc"] = {}
for m in ("ens_mlp", "admix_generic", "proposed"):
    bs = boot(t, lambda x, m=m: slope(x, f"{m}|conf_err"))
    R["A2_slope_conf_err_per_0.1tc"][m] = {"est": slope(t, f"{m}|conf_err"), "lo": float(np.percentile(bs, 2.5)), "hi": float(np.percentile(bs, 97.5))}
f = lambda x: slope(x, "proposed|conf_err") - slope(x, "ens_mlp|conf_err")
bs = boot(t, f); est = f(t)
R["A2_slope_conf_err_per_0.1tc"]["proposed_minus_ens_mlp"] = {"est": float(est), "lo": float(np.percentile(bs, 2.5)), "hi": float(np.percentile(bs, 97.5)),
                                                             "p": float(max(2 * min((bs <= 0).mean(), (bs >= 0).mean()), 1 / B))}
sites = d["site"].value_counts(); sites = sites[sites >= 15].index
R["B1_by_site"] = {}
for s in sites:
    g = d[d["site"] == s]
    R["B1_by_site"][s] = {"n": int(len(g)), **{m: {"coverage": float(g[f"{m}|hit"].mean()), "size": float(g[f"{m}|set_size"].mean()),
                                                    "conf_err": float(g[f"{m}|conf_err"].mean())} for m in ("ens_mlp", "admix_generic", "proposed")}}
R["overall"] = {m: {"coverage": float(d[f"{m}|hit"].mean()), "conf_err": float(d[f"{m}|conf_err"].mean()), "top1": float(d[f"{m}|correct"].mean())} for m in MODELS}
R["B2_needed"] = any(R["B1_by_site"][s][m]["coverage"] < 0.85 for s in R["B1_by_site"] for m in ("ens_mlp", "proposed"))
json.dump(R, open(OUT, "w"), indent=1)
print(json.dumps({k: R[k] for k in ("n_patients", "n_missing_tc", "A2_slope_conf_err_per_0.1tc", "B2_needed")}, indent=1))
