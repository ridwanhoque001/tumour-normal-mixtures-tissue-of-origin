import json, numpy as np
from figstyle import *
A = json.load(open("run20/aggregate.json"))
MS = [("ens_mlp", "Plain network", C["plain"]), ("ncc", "Centroid", "#999999"), ("ncc_contam", "Centroid + liver mixing\n(knows site)", "#56B4E9"),
      ("ncc_site", "Centroid + site mixing\n(no site input)", "#009E73"), ("proposed", "Proposed (training-time)", C["proposed"]), ("hybrid", "Hybrid", "#CC79A7")]
fig, axs = plt.subplots(2, 2, figsize=(10, 8.6), gridspec_kw=dict(wspace=0.45, hspace=0.45)); axs = axs.flatten()
ax = axs[0]
for i, (k, n, c) in enumerate(MS):
    m, s = A[k]["coh_lihc"]; ax.barh(i, m * 100, xerr=s * 100, color=c, capsize=2)
    ax.text((m + s) * 100 + 1.2, i, f"{m*100:.1f}", va="center", fontsize=7)
ax.set_yticks(range(len(MS))); ax.set_yticklabels([n for _, n, _ in MS], fontsize=7.5); ax.invert_yaxis()
ax.set_xlabel("Called liver cancer (%)"); ax.set_title("Liver metastases, 4 cohorts\n(356 samples)"); ax.set_xlim(0, 36); tag(ax, "a")
ax = axs[1]
for k, n, c in MS:
    x, xs = A[k]["test_correct"]; yv, ys = A[k]["coh_correct"]
    ax.errorbar(x * 100, yv * 100, yerr=ys * 100, xerr=xs * 100, fmt="o", color=c, ms=7, capsize=2)
    off = {"ncc_contam": (6, -14), "ncc_site": (6, 6), "hybrid": (-12, 8), "proposed": (-40, -16)}.get(k, (6, 4))
    ax.annotate(n.split("\n")[0], (x * 100, yv * 100), xytext=off, textcoords="offset points", fontsize=6.5)
ax.set_xlabel("Accuracy, TCGA primary tumours (%)"); ax.set_ylabel("Accuracy, liver metastasis cohorts (%)")
ax.set_xlim(86, 99.5); ax.set_ylim(64, 100); ax.set_title("No single method wins both"); tag(ax, "b")
ax = axs[2]; groups = [("test_conf_err", "TCGA\nprimaries"), ("coh_conf_err", "Liver metastasis\ncohorts"), ("metliver_conf_err", "MET500\nliver biopsies"), ("metnonliver_conf_err", "MET500\nother sites")]
w = 0.13
for i, (k, n, c) in enumerate(MS):
    v = np.array([A[k][g] for g, _ in groups]) * 100
    ax.bar(np.arange(4) + (i - 2.5) * w, v[:, 0], w, yerr=v[:, 1], color=c, capsize=1.5, label=n.replace("\n", " "))
ax.set_xticks(range(4)); ax.set_xticklabels([n for _, n in groups], fontsize=7.5); ax.set_ylabel("Confident errors (%)\n(90% set of one label, wrong)")
ax.set_title("Confident errors by setting"); ax.legend(fontsize=6.3, frameon=False, loc="upper left"); ax.set_ylim(0, 52); tag(ax, "c")
ax = axs[3]
for k, n, c in MS:
    cv, cs = A[k]["coh_cover"]; sz, ss = A[k]["coh_size"]
    ax.errorbar(sz, cv * 100, xerr=ss, yerr=cs * 100, fmt="o", color=c, ms=7, capsize=2)
ax.axhline(90, color="black", ls=":", lw=1); ax.text(0.05, 91.5, "target 90%", fontsize=7)
ax.set_xlabel("Mean set size (labels)"); ax.set_ylabel("Coverage, liver metastasis cohorts (%)")
ax.set_title("Neural models abstain\n(empty sets) under shift"); ax.set_xlim(0, 1.2); ax.set_ylim(0, 100); tag(ax, "d")
save(fig, "fig_baselines")
