import numpy as np
from sklearn.decomposition import PCA
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
z = np.load("run17/atlas_seed0.npz", allow_pickle=True)
cls = list(z["classes"]); yt = z["y_test"]; fg = z["fgrid"]; iL = cls.index("LIHC")
cmap = LinearSegmentedColormap.from_list("w2r", ["#FFFFFF", "#FDD0A2", "#D55E00", "#7F2704"])
types = [c for c in cls if c != "LIHC" and (yt == cls.index(c)).sum() >= 20]
fig = plt.figure(figsize=(9.6, 11)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], wspace=0.3, hspace=0.3)
for k, (nm, ttl) in enumerate([("plain_ens", "Plain ensemble"), ("proposed", "Proposed")]):
    ax = fig.add_subplot(gs[0, k]); P = z[f"P_{nm}"]
    M = np.array([[(P[i][yt == cls.index(c)].argmax(1) == iL).mean() * 100 for i in range(len(fg))] for c in types])
    o = np.argsort(-M[:, 3]) if k == 0 else order; order = o if k == 0 else order
    im = ax.imshow(M[order], cmap=cmap, vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(len(fg))); ax.set_xticklabels([f"{int(f*100)}" for f in fg]); ax.set_xlabel("Liver mixed in (%)")
    ax.set_yticks(range(len(types))); ax.set_yticklabels([types[i] for i in order] if k == 0 else [], fontsize=7)
    ax.set_title(f"{ttl}: % called LIHC"); tag(ax, "ab"[k])
cax = ax.inset_axes([0.1, 0.5, 0.8, 0.035]); cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("Tumours called liver cancer (%)", fontsize=7.5)
ax.text(0.5, 0.33, "almost no tumour type is called LIHC\nat any liver fraction", transform=ax.transAxes, ha="center", fontsize=7.5)
# embedding trajectory (plain ensemble penultimate layer)
ax = fig.add_subplot(gs[1, 0]); E = z["E_plain_ens"]; Ep = z["E_proposed"]
pca = PCA(2, random_state=0).fit(E[0]); Z0 = pca.transform(E[0])
ax.scatter(*Z0.T, s=3, color=C["light"], lw=0, rasterized=True)
lz = Z0[yt == iL]; ax.scatter(*lz.T, s=5, color="black", lw=0, label="LIHC (unmixed)", rasterized=True)
for c, col in [("BRCA", "#0072B2"), ("PRAD", "#009E73"), ("COAD", "#CC79A7"), ("LUAD", "#E69F00")]:
    tr = np.array([pca.transform(E[i][yt == cls.index(c)]).mean(0) for i in range(len(fg))])
    ax.plot(*tr.T, "-o", color=col, ms=3.5, lw=1.8, label=f"{c}, 0 to 70% liver")
    ax.annotate("", tr[-1], tr[-2], arrowprops=dict(arrowstyle="-|>", color=col, lw=1.6))
ax.set_xlabel("PC 1 of network features"); ax.set_ylabel("PC 2"); ax.set_title("Plain network: tumours drift to LIHC")
ax.legend(fontsize=6.5, loc="best"); tag(ax, "c")
# gene-set neutralisation, 5 seeds (run 18)
import json
A = json.load(open("run18/aggregate.json"))["plain_ens"]["neutral"]
ax = fig.add_subplot(gs[1, 1]); xs = np.array([50, 100, 200])
for f, ls in [("0.3", "-"), ("0.5", "--")]:
    L = np.array([A[f"L{n}_f{f}"]["liver_set"] for n in xs]) * 100; Rn = np.array([A[f"L{n}_f{f}"]["random"] for n in xs]) * 100
    ax.errorbar(xs, Rn[:, 0], Rn[:, 1], color=C["grey"], ls=ls, marker="s", ms=4, capsize=2, label=f"random genes, {int(float(f)*100)}% liver")
    ax.errorbar(xs, L[:, 0], L[:, 1], color=C["plain"], ls=ls, marker="o", ms=4, capsize=2, label=f"liver-specific genes, {int(float(f)*100)}% liver")
ax.set_xticks(xs); ax.set_xlabel("Genes neutralised (top liver-specific in\nGTEx training donors, or random)")
ax.set_ylabel("Tumours called LIHC (%), plain model"); ax.set_ylim(0, 100)
ax.set_title("Removing the hepatocyte programme"); ax.legend(fontsize=6.3, loc="upper right", bbox_to_anchor=(1.0, 0.66), frameon=False); tag(ax, "d")
save(fig, "fig_network")
