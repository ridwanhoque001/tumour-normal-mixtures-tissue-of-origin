"""Figure 2: MET500 development cohort, coverage and confident errors by biopsy site, and by tumour-content bin.
Solid black text and axes. Reads run15/aggregate15.json (seed-mean per patient). Exploratory; no intervals drawn."""
import json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "black", "axes.linewidth": 1.0})
A = json.load(open("run15/aggregate15.json")); S = A["B1_by_site"]
sites = [s for s in ("liver", "lymph_node", "soft_tissue", "bone_marrow", "lung", "skin") if s in S]
lab = {"liver": "Liver", "lymph_node": "Lymph\nnode", "soft_tissue": "Soft\ntissue", "bone_marrow": "Bone\nmarrow", "lung": "Lung", "skin": "Skin"}
cols = {"ens_mlp": "#bdbdbd", "proposed": "#222222"}
fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.4), gridspec_kw={"width_ratios": [1.15, 1.15, 0.9]})
def bars(ax, key, scale=100):
    for i, s in enumerate(sites):
        for j, m in enumerate(("ens_mlp", "proposed")):
            ax.bar(i + j * 0.38, S[s][m][key] * scale, 0.36, color=cols[m], edgecolor="black", linewidth=0.8)
    ax.set_xticks([i + 0.19 for i in range(len(sites))]); ax.set_xticklabels([f"{lab[s]}\nn={S[s]['n']}" for s in sites], fontsize=6.8)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax = axes[0]; bars(ax, "coverage"); ax.axhline(90, color="black", ls="--", lw=0.9)
ax.text(len(sites) - 0.4, 91.5, "target 90%", ha="right", fontsize=7); ax.set_ylim(0, 105)
ax.set_ylabel("Empirical coverage (%)"); ax.set_title("a  Set coverage by biopsy site", loc="left", fontsize=9, fontweight="bold")
ax = axes[1]; bars(ax, "conf_err")
ax.legend(handles=[Patch(facecolor=cols["ens_mlp"], edgecolor="black", label="Plain ensemble"), Patch(facecolor=cols["proposed"], edgecolor="black", label="Proposed")], frameon=False, fontsize=7, loc="upper right"); ax.set_ylabel("Confident errors (% of patients)")
ax.set_title("b  Confident errors by biopsy site", loc="left", fontsize=9, fontweight="bold")
ax = axes[2]; bins = ["<0.4", "0.4-0.6", "0.6-0.8", ">=0.8"]
for j, m in enumerate(("ens_mlp", "proposed")):
    ax.bar(np.arange(4) + j * 0.38, [A["A1_by_bin"][m][b]["conf_err"] * 100 for b in bins], 0.36, color=cols[m], edgecolor="black", linewidth=0.8)
ax.set_xticks(np.arange(4) + 0.19); ax.set_xticklabels(["<0.4", "0.4 to 0.6", "0.6 to 0.8", ">=0.8"], fontsize=7)
ax.set_xlabel("Tumour content"); ax.set_ylabel("Confident errors (%)"); ax.set_ylim(0, 20)
ax.set_title("c  By tumour content", loc="left", fontsize=9, fontweight="bold")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
fig.text(0.5, 0.005, "Sets calibrated on TCGA primary tumours (90% target). Seed-mean per patient, 437 MET500 patients; exploratory development data; no intervals shown.", ha="center", fontsize=7)
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig("fig22_met500_sites.png", dpi=300); plt.savefig("fig22_met500_sites.pdf"); print("ok")
