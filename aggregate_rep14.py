"""Aggregate run 14 replication (protocol-v1 bank) exactly as aggregate14.py: seed mean per sample,
patient mean, study-stratified paired patient bootstrap (10,000)."""
import sys, json
import numpy as np, pandas as pd

d = pd.read_csv(sys.argv[1]); OUT = sys.argv[2]
ex = d[d["excluded"].fillna("") != ""]
d = d[d["excluded"].fillna("") == ""]
num = [c for c in d.columns if "|" in c and not c.endswith("|pred")]
s = d.groupby(["cohort", "sample", "patient", "site", "kind"], as_index=False)[num].mean()
rng = np.random.default_rng(14); B = 10000


def boot(p, a, b=None):
    v = p[a].to_numpy() - (p[b].to_numpy() if b else 0)
    groups = [np.flatnonzero(p["cohort"].to_numpy() == c) for c in p["cohort"].unique()]
    bs = np.array([v[np.concatenate([g[rng.integers(0, len(g), len(g))] for g in groups])].mean() for _ in range(B)])
    o = {"est": float(v.mean()), "lo": float(np.percentile(bs, 2.5)), "hi": float(np.percentile(bs, 97.5)), "n_patients": int(len(v))}
    if b:
        o["p"] = float(max(2 * min((bs <= 0).mean(), (bs >= 0).mean()), 1 / B))
    return o


def block(sub):
    p = sub.groupby(["cohort", "patient"], as_index=False)[num].mean()
    r = {}
    for o in ("lihc", "hep", "correct"):
        r[o] = {a: boot(p, f"{a}|{o}") for a in ("plain", "organ_admix_mixup")}
        r[o]["candidate_minus_plain"] = boot(p, f"organ_admix_mixup|{o}", f"plain|{o}")
    return r


crc = s[s["cohort"].str.startswith("crc")]
R = {"excluded_sample_seed_rows": int(len(ex)), "excluded_samples": sorted(ex["sample"].unique().tolist()),
     "crc_liver_pooled": block(crc[(crc["kind"] == "met") & (crc["site"] == "liver")]),
     "crc_liver_by_study": {c: block(crc[(crc["cohort"] == c) & (crc["kind"] == "met") & (crc["site"] == "liver")]) for c in crc["cohort"].unique()},
     "prad_liver": block(s[(s["cohort"] == "prad126078") & (s["site"] == "liver")]),
     "prad_all": block(s[s["cohort"] == "prad126078"])}
json.dump(R, open(OUT, "w"), indent=1)
q = R["crc_liver_pooled"]["lihc"]
print("REPLICATION false LIHC, CRC liver mets:", {k: round(v["est"], 3) for k, v in q.items()}, q["candidate_minus_plain"])
