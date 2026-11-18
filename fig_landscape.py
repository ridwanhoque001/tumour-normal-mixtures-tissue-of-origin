import numpy as np, umap
from sklearn.decomposition import PCA
from figstyle import *
z = np.load("run17/atlas_seed0.npz", allow_pickle=True)
cls = z["classes"]; yt = z["y_test"]
Ft, Fg, Fm = z["F_tcga"], z["F_gtex"], z["F_met"]
Xa = np.vstack([Ft, Fg, Fm]); pca = PCA(50, random_state=0).fit(Ft)
import os
U = np.load("run17/umap_coords.npy") if os.path.exists("run17/umap_coords.npy") else umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=0).fit_transform(pca.transform(Xa))
nT, nG = len(Ft), len(Fg); Ut, Ug, Um = U[:nT], U[nT:nT + nG], U[nT + nG:]
np.save("run17/umap_coords.npy", U)
fig, ax = plt.subplots(1, 3, figsize=(15, 5)); plt.subplots_adjust(wspace=0.08)
cmap = plt.get_cmap("tab20"); cmap2 = plt.get_cmap("tab20b")
import colorsys
PAL = [colorsys.hls_to_rgb((i * 0.618) % 1, 0.42 if i % 2 else 0.55, 0.75) for i in range(33)]
col = lambda k: PAL[k]
for k, c in enumerate(cls):
    m = yt == k; ax[0].scatter(*Ut[m].T, s=8, color=col(k), lw=0, rasterized=True)
    if m.sum() >= 30:
        cx, cy = np.median(Ut[m], 0); ax[0].text(cx, cy, c, fontsize=6.5, ha="center", va="center", fontweight="bold",
                                                  bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.7))
ax[0].set_title(f"TCGA held-out primary tumours ({nT}, 33 types)")
ax[1].scatter(*Ut.T, s=3, color=C["light"], lw=0, rasterized=True, label="TCGA tumours")
gs = z["gtex_site"]; top = [s for s in ["Liver", "Lung", "Muscle", "Blood", "Brain", "Skin", "Adipose Tissue", "Spleen"]]
pal = ["#000000", "#CC79A7", "#56B4E9", "#E69F00", "#009E73", "#D55E00", "#F0E442", "#0072B2"]
for s, c in zip(top, pal):
    m = gs == s; ax[1].scatter(*Ug[m].T, s=6, color=c, lw=0, label=f"GTEx {s.lower()} ({m.sum()})", rasterized=True)
ax[1].set_title("Normal tissues (GTEx, held-out donors)"); ax[1].legend(fontsize=6.5, markerscale=2.5, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=3)
ax[2].scatter(*Ut.T, s=3, color=C["light"], lw=0, rasterized=True)
ms = z["met_site"]; li = yt == list(cls).index("LIHC")

for s, c, l in [("liver", "#D55E00", "liver biopsies"), ("lymph_node", "#0072B2", "lymph-node biopsies"), ("soft_tissue", "#009E73", "soft-tissue biopsies")]:
    m = ms == s; ax[2].scatter(*Um[m].T, s=14, color=c, lw=0.3, edgecolor="white", label=f"MET500 {l} ({m.sum()})")
ax[2].scatter(*Ut[li].T, s=10, color="black", lw=0, zorder=5, label="TCGA liver cancer (LIHC)")
cx, cy = np.median(Ut[li], 0); ax[2].text(cx, cy - 1.2, "LIHC", fontsize=8, fontweight="bold", ha="center", va="top", zorder=6, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="black", lw=0.5))
ax[2].set_title("Metastases (MET500) on the same map"); ax[2].legend(fontsize=6.5, markerscale=1.5, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=2)
lo, hi = U.min(0) - 0.5, U.max(0) + 0.5
for a, t in zip(ax, "abc"):
    a.set_xlim(lo[0], hi[0]); a.set_ylim(lo[1], hi[1])
    a.set_xticks([]); a.set_yticks([]); a.set_ylabel("UMAP 2" if t == "a" else ""); tag(a, t)
save(fig, "fig_landscape")
