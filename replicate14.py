"""Run 14 replication: protocol-v1 model bank (TCGA normals, training-only genes), frozen checkpoints.

Same native cohort matrices as run 14. Transform as in the bank's own frozen evaluator
(evaluate_frozen_lockbox.ranks): rank measured panel genes within sample, divide by measured count,
absent genes 0.5; samples below 80% panel coverage excluded. Arms: plain vs organ_admix_mixup.
usage: python replicate14.py MODEL_DIR OUT_DIR
"""
import sys, os, json, hashlib
import numpy as np, pandas as pd, torch, torch.nn as nn

MD, OD = sys.argv[1], sys.argv[2]; os.makedirs(OD, exist_ok=True)
LD = "data_locked14"
COHORTS = ["crc50760", "crc18549", "crc131418", "crc159216", "prad126078"]
ARMS = ["plain", "organ_admix_mixup"]
MIN_COV = 0.80


class MLP(nn.Module):
    def __init__(self, d, k, mu, sd):
        super().__init__(); self.register_buffer("mu", torch.as_tensor(mu, dtype=torch.float32)); self.register_buffer("sd", torch.as_tensor(sd, dtype=torch.float32))
        self.f = nn.Sequential(nn.Linear(d, 512), nn.ReLU(), nn.Dropout(.2), nn.Linear(512, 128), nn.ReLU(), nn.Dropout(.2), nn.Linear(128, k))
    def forward(self, x): return self.f((x - self.mu) / self.sd)


def ranks(values, present):
    ix = np.flatnonzero(present); out = np.full(len(values), .5, dtype=np.float32)
    if len(ix):
        v = values[ix]; order = np.argsort(v, kind="mergesort"); sv = v[order]
        starts = np.r_[0, np.flatnonzero(sv[1:] != sv[:-1]) + 1]; ends = np.r_[starts[1:], len(sv)]
        rr = np.empty(len(ix), dtype=np.float32)
        for a, b in zip(starts, ends): rr[order[a:b]] = ((a + 1 + b) / 2.0) / len(ix)
        out[ix] = rr
    return out


# checkpoint integrity against the bank's own checksum file
sums = pd.read_csv(os.path.join(MD, "..", "INTERNAL_ANALYSIS_SHA256SUMS.csv"))
pathcol = [c for c in sums.columns if "path" in c.lower() or "file" in c.lower()][0]
hashcol = [c for c in sums.columns if "sha" in c.lower()][0]
known = {os.path.basename(str(p).replace("\\", "/")).strip(): str(h).strip().lower() for p, h in zip(sums[pathcol], sums[hashcol])}
check = {}
for s in range(5):
    for a in ARMS:
        fn = f"seed_{s}_{a}.pt"
        h = hashlib.sha256(open(os.path.join(MD, fn), "rb").read()).hexdigest()
        check[fn] = {"sha256": h, "matches_bank_record": known.get(fn) == h}
json.dump(check, open(os.path.join(OD, "checkpoint_check.json"), "w"), indent=1)
print("checkpoints matching bank record:", sum(v["matches_bank_record"] for v in check.values()), "of", len(check))

rows = []
for coh in COHORTS:
    expr = pd.read_parquet(os.path.join(LD, f"{coh}_expr.parquet"))
    meta = pd.read_csv(os.path.join(LD, f"{coh}_meta.csv"), dtype=str)
    labels = {"COLO": ["COAD", "READ"], "PRAD": ["PRAD"]}[meta["label"].iloc[0]]
    for s in range(5):
        cks = {a: torch.load(os.path.join(MD, f"seed_{s}_{a}.pt"), map_location="cpu", weights_only=False) for a in ARMS}
        genes = cks["plain"]["genes"]; classes = cks["plain"]["classes"]
        iL = classes.index("LIHC"); iC = classes.index("CHOL"); lab = [classes.index(l) for l in labels]
        models = {}
        for a, ck in cks.items():
            assert ck["genes"] == genes
            ms = []
            for st in ck["members"]:
                m = MLP(2000, 33, ck["mu"], ck["sd"]); m.load_state_dict(st); m.eval(); ms.append(m)
            models[a] = ms
        sub = expr.reindex(genes)
        for _, r in meta.iterrows():
            v = sub[r["sample"]].to_numpy(np.float32); pres = np.isfinite(v); cov = float(pres.mean())
            if cov < MIN_COV:
                rows.append({"cohort": coh, "seed": s, "sample": r["sample"], "excluded": "coverage", "coverage": cov}); continue
            x = torch.as_tensor(ranks(v, pres)[None, :])
            rec = {"cohort": coh, "seed": s, "sample": r["sample"], "patient": r["patient"], "site": r["site"], "kind": r["kind"], "coverage": cov, "excluded": ""}
            with torch.no_grad():
                for a in ARMS:
                    p = np.mean([torch.softmax(m(x), 1).numpy()[0] for m in models[a]], 0)
                    k = int(p.argmax())
                    rec[f"{a}|pred"] = classes[k]; rec[f"{a}|lihc"] = int(k == iL); rec[f"{a}|hep"] = int(k in (iL, iC))
                    rec[f"{a}|correct"] = int(k in lab)
            rows.append(rec)
    print(coh, "done")
pd.DataFrame(rows).to_csv(os.path.join(OD, "replication_per_sample_seed.csv"), index=False)
