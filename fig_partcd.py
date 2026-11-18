import json, numpy as np, collections
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
A21 = json.load(open("run21/aggregate.json")); A22 = json.load(open("run22/aggregate.json"))
D = json.load(open("run22/aurora_seed0.json"))
fig = plt.figure(figsize=(10, 9)); gs = fig.add_gridspec(2, 2, wspace=0.45, hspace=0.5); axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
# a: estimated background tissue by biopsy site (AURORA, seed 0)
ax = axs[0]
def grp(s):
    s = s.lower(); return {"liver": "Liver", "lymph node": "Lymph node", "brain": "Brain", "lung": "Lung/pleura", "pleura": "Lung/pleura"}.get(s, "Other")
sites = [grp(s) for s in D["cohort"]["sites"]]; est = D["comp_coh_tissue"]
rows = ["Liver", "Brain", "Lung/pleura", "Lymph node", "Other"]; cols = ["Liver", "Brain", "Lung", "Adipose Tissue", "Spleen", "Muscle", "Skin", "Blood", "pure"]
M = np.array([[sum(1 for s, e in zip(sites, est) if s == r and e == c) for c in cols] for r in rows], float)
Mp = M / M.sum(1, keepdims=True) * 100
cm = LinearSegmentedColormap.from_list("w2b", ["#FFFFFF", "#9ECAE1", "#0072B2", "#08306B"])
ax.imshow(Mp, cmap=cm, vmin=0, vmax=100, aspect="auto")
for i in range(len(rows)):
    for j in range(len(cols)):
        if M[i, j]: ax.text(j, i, int(M[i, j]), ha="center", va="center", fontsize=7.5, color="white" if Mp[i, j] > 55 else "black")
ax.set_xticks(range(len(cols))); ax.set_xticklabels(["Liver", "Brain", "Lung", "Adipose", "Spleen", "Muscle", "Skin", "Blood", "none"], rotation=45, ha="right", fontsize=7.5)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{r} ({int(M[i].sum())})" for i, r in enumerate(rows)], fontsize=7.5)
ax.set_xlabel("Background tissue estimated from expression\n(no label, no site given)"); ax.set_ylabel("Recorded biopsy site (AURORA)")
ax.set_title("Biopsy background is visible in the profile"); tag(ax, "a")
# b: coverage of 90% sets, proposed, by variant and setting
ax = axs[1]; V = [("C0", "Standard"), ("C2", "Simulated mixtures"), ("C3", "Composition-matched"), ("C1", "Never empty")]
G = [("test", "TCGA\nprimaries"), ("coh", "Liver\ncohorts"), ("metliver", "MET500\nliver"), ("metother", "MET500\nother")]
cols_v = ["#8C8C8C", "#9ECAE1", "#0072B2", "#E69F00"]; w = 0.2
for i, ((v, n), c) in enumerate(zip(V, cols_v)):
    m = [A21["proposed"][v][g + "_cover"][0] * 100 for g, _ in G]; s = [A21["proposed"][v][g + "_cover"][1] * 100 for g, _ in G]
    ax.bar(np.arange(4) + (i - 1.5) * w, m, w, yerr=s, color=c, capsize=1.5, label=n)
ax.axhline(90, color="black", ls=":", lw=1); ax.axhline(85, color="black", ls="--", lw=0.8)
ax.text(3.55, 86.2, "pass rule 85%", fontsize=6.5, ha="right"); ax.set_xticks(range(4)); ax.set_xticklabels([n for _, n in G], fontsize=7.5)
ax.set_ylabel("Coverage of 90% sets (%), proposed"); ax.set_ylim(0, 120); ax.set_yticks(range(0, 101, 20)); ax.legend(fontsize=6.5, frameon=False, loc="upper center", ncol=2)
ax.set_title("Label-free recalibration does not\nrestore coverage on metastases"); tag(ax, "b")
# c: AURORA by site, accuracy and confident errors
ax = axs[2]; S = ["all", "liver", "brain", "lung/pleura", "lymph node", "other"]; SL = ["All\n(79)", "Liver\n(18)", "Brain\n(9)", "Lung,\npleura (11)", "Lymph\nnode (11)", "Other\n(30)"]
MS = [("ens_mlp", "Plain network", C["plain"]), ("ncc_site", "Centroid + site mixing", "#009E73"), ("proposed", "Proposed", C["proposed"])]
w = 0.26
for i, (k, n, c) in enumerate(MS):
    acc = [A22["aurora"][k][s]["acc"] * 100 for s in S]; ce = [A22["aurora"][k][s]["C0_conf_err"] * 100 for s in S]
    x = np.arange(len(S)) + (i - 1) * w
    ax.bar(x, acc, w, color=c, label=n)
    ax.scatter(x, ce, marker="v", color="black", s=14, zorder=3, label="confident errors" if i == 2 else None)
ax.set_xticks(range(len(S))); ax.set_xticklabels(SL, fontsize=7.2); ax.set_ylabel("Accuracy (%) bars; confident errors (%) triangles")
ax.set_ylim(0, 120); ax.set_yticks(range(0, 101, 20)); ax.legend(fontsize=6.5, frameon=False, loc="upper center", ncol=2); ax.set_title("Breast cancer metastases at many sites (AURORA)"); tag(ax, "c")
save(fig, "fig_partcd")
