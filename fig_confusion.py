import json, glob, numpy as np, pandas as pd
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
D = [json.load(open(f)) for f in sorted(glob.glob("run16/seed?.json"))]
m = D[0]["met500"]; cls = np.array(m["classes"]); coh = np.array(m["cohort"]); site = np.array(m["site"]); tm = np.array(m["true_mask"], bool)
P = {nm: np.mean([np.array(d["met500"][nm]["prob"]) for d in D], 0) for nm in ["ens_mlp", "proposed"]}
GN = {"BRCA": "Breast", "PRAD": "Prostate", "SARC": "Sarcoma", "CHOL": "Bile duct", "HNSC": "Head and neck", "LUNG": "Lung", "BLCA": "Bladder",
      "SKCM": "Melanoma", "PAAD": "Pancreas", "OV": "Ovary", "ESCA": "Oesophagus", "COLO": "Colorectal", "ACC": "Adrenal", "STAD": "Stomach",
      "KDNY": "Kidney", "HCC": "Liver (HCC)", "GBM": "Brain", "THYM": "Thymus", "THCA": "Thyroid", "TGCT": "Testis"}
cnt = pd.Series(coh).value_counts(); rows = [c for c in cnt.index if cnt[c] >= 8]
cmap = LinearSegmentedColormap.from_list("w2b", ["#FFFFFF", "#9ECAE1", "#08306B"])
fig = plt.figure(figsize=(15, 6.2)); gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.75], wspace=0.35)
pred = {nm: cls[P[nm].argmax(1)] for nm in P}
colset = pd.Series(np.concatenate([pred["ens_mlp"], pred["proposed"]])).value_counts()
cols = [c for c in colset.index if colset[c] >= 6][:16]
for k, (nm, ttl) in enumerate([("ens_mlp", "Plain ensemble"), ("proposed", "Proposed")]):
    ax = fig.add_subplot(gs[0, k])
    M = np.array([[np.mean(pred[nm][coh == r] == c) * 100 for c in cols] for r in rows])
    ax.imshow(M, cmap=cmap, vmin=0, vmax=100, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            if M[i, j] >= 5: ax.text(j, i, f"{M[i,j]:.0f}", ha="center", va="center", fontsize=6.3, color="white" if M[i, j] > 55 else "black")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=90, fontsize=7); ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{GN.get(r, r)} ({cnt[r]})" for r in rows] if k == 0 else [], fontsize=7.5)
    if "LIHC" in cols:
        j = cols.index("LIHC"); ax.add_patch(plt.Rectangle((j - 0.5, -0.5), 1, len(rows), fill=False, ec=C["plain"], lw=1.6))
    ax.set_xlabel("Predicted TCGA class"); ax.set_title(f"{ttl}: true origin vs prediction (% of row)"); tag(ax, "ab"[k])
ax = fig.add_subplot(gs[0, 2])
SN = {"liver": "Liver", "lymph_node": "Lymph node", "soft_tissue": "Soft tissue", "bone_marrow": "Bone marrow", "lung": "Lung", "skin": "Skin"}
sites = [s for s in SN if (site == s).sum() >= 15]
acc = {nm: [np.mean(tm[site == s][np.arange((site == s).sum()), P[nm][site == s].argmax(1)]) * 100 for s in sites] for nm in P}
yy = np.arange(len(sites))[::-1]
ax.barh(yy + 0.2, acc["ens_mlp"], 0.38, color=C["plain"], label="Plain ensemble"); ax.barh(yy - 0.2, acc["proposed"], 0.38, color=C["proposed"], label="Proposed")
for i, s in zip(yy, sites):
    ax.text(acc["ens_mlp"][sites.index(s)] + 1, i + 0.2, f"{acc['ens_mlp'][sites.index(s)]:.0f}", va="center", fontsize=7)
    ax.text(acc["proposed"][sites.index(s)] + 1, i - 0.2, f"{acc['proposed'][sites.index(s)]:.0f}", va="center", fontsize=7)
ax.set_yticks(yy); ax.set_yticklabels([f"{SN[s]} ({(site == s).sum()})" for s in sites]); ax.set_xlim(0, 105)
ax.set_xlabel("Accuracy (%)"); ax.set_title("Accuracy by biopsy site", pad=22); ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2); tag(ax, "c")
save(fig, "fig_confusion")
print("LIHC share of liver biopsies:", {nm: float(np.mean(pred[nm][site == "liver"] == "LIHC")) for nm in P})
