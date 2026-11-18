import json, numpy as np
from figstyle import *
R = json.load(open("run24/analysis.json"))["curves"]
fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.7), gridspec_kw=dict(wspace=0.32))
for ax, (g, t) in zip(axs, [("coh", "Liver cohorts (356)"), ("metliver", "MET500 liver (123)"), ("metother", "MET500 other sites (314)")]):
    for m, n, c in [("ens_mlp", "Plain ensemble", C["plain"]), ("ncc_site", "Centroid, site mixing", "#009E73"), ("proposed", "Proposed", C["proposed"])]:
        a = np.array(R[f"{m}|{g}"]); ax.plot(a[:, 0] * 100, a[:, 1] * 100, color=c, lw=2, label=n)
    ax.axhline(2, color="black", ls=":", lw=1); ax.text(2, 2.6, "2%", fontsize=7)
    ax.set_xlabel("Cases answered (%)"); ax.set_title(t); ax.set_xlim(0, 100); ax.set_ylim(0, 32 if g != "coh" else 32)
axs[0].set_ylabel("Confident errors (% of all cases)"); axs[0].legend(fontsize=7, frameon=False, loc="upper left")
for a, l in zip(axs, "abc"): tag(a, l)
save(fig, "fig_riskcov")
