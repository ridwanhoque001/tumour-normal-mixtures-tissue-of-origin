"""Fig. 5 (v4), from run25/aggregate25.json and run25/analysis.json. Bars are seed means, dots individual seeds."""
import json, numpy as np
from figstyle import *
A = json.load(open("run25/aggregate25.json"))["models"]; R = json.load(open("run25/analysis.json"))["curves"]
MS = [("ens_mlp", "Plain ensemble", C["plain"]), ("ncc", "Centroid", "#999999"), ("ncc_contam", "Centroid, liver mixing\n(site known)", "#56B4E9"),
      ("ncc_site", "Centroid, site mixing\n(no site)", "#009E73"), ("proposed", "Proposed", C["proposed"]), ("hybrid", "Hybrid (secondary)", "#CC79A7")]
g = lambda m, grp, k: (100 * A[m][grp][k]["mean"], 100 * A[m][grp][k]["sd"], 100 * np.array(A[m][grp][k]["seeds"]))
rng = np.random.default_rng(0)
fig = plt.figure(figsize=(10, 12.2)); gs = fig.add_gridspec(3, 6, hspace=0.62, wspace=1.4, height_ratios=[1, 1, 0.8])
axs = [fig.add_subplot(gs[0, :3]), fig.add_subplot(gs[0, 3:]), fig.add_subplot(gs[1, :3]), fig.add_subplot(gs[1, 3:]),
       fig.add_subplot(gs[2, :2]), fig.add_subplot(gs[2, 2:4]), fig.add_subplot(gs[2, 4:])]
ax = axs[0]
for i, (k, n, c) in enumerate(MS):
    m, s, v = g(k, "liver_cohorts", "false_lihc"); ax.barh(i, m, color=c, height=0.7)
    ax.scatter(v, i + rng.uniform(-0.18, 0.18, len(v)), s=9, color="black", zorder=3, lw=0)
    ax.text(max(v.max(), m) + 1.0, i, f"{m:.1f}", va="center", fontsize=7)
ax.set_yticks(range(len(MS))); ax.set_yticklabels([n for _, n, _ in MS], fontsize=7.5); ax.invert_yaxis()
ax.set_xlabel("Called liver cancer (%)"); ax.set_title(f"Liver metastases, 4 cohorts ({A['proposed']['liver_cohorts']['acc']['seeds'].__len__()} seeds)"); tag(ax, "a")
ax.set_title("Liver metastases, 4 cohorts (356 samples)"); ax.set_xlim(0, max(40, ax.get_xlim()[1]))
ax = axs[1]
lab_pos = {"ens_mlp": (94.3, 66.0), "ncc": (89.2, 76.0), "ncc_contam": (88.0, 91.5), "ncc_site": (89.6, 99.3), "proposed": (95.6, 90.5), "hybrid": (93.6, 97.8)}
for k, n, c in MS:
    x, xs, xv = g(k, "tcga", "acc"); y, ys, yv = g(k, "liver_cohorts", "acc")
    ax.scatter(xv, yv, s=10, color=c, alpha=0.6, lw=0); ax.errorbar(x, y, xerr=xs, yerr=ys, fmt="o", color=c, ms=7, capsize=2, mec="black", mew=0.5)
    ax.annotate(n.replace("\n", " "), (x, y), xytext=lab_pos[k], fontsize=6.5, arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
ax.set_xlabel("Accuracy, TCGA primary tumours (%)"); ax.set_ylabel("Accuracy, liver metastasis cohorts (%)"); ax.set_title("No single method wins both"); ax.set_ylim(60, 101); ax.set_xlim(87, 98.5); tag(ax, "b")
ax = axs[2]; groups = [("tcga", "TCGA\nprimaries"), ("liver_cohorts", "Liver metastasis\ncohorts"), ("metliver", "MET500\nliver biopsies"), ("metother", "MET500\nother sites")]
w = 0.13
for i, (k, n, c) in enumerate(MS):
    for j, (gr, _) in enumerate(groups):
        m, s, v = g(k, gr, "ce"); x = j + (i - 2.5) * w
        ax.bar(x, m, w, color=c, label=n.replace("\n", " ") if j == 0 else None)
        ax.scatter(np.full(len(v), x), v, s=5, color="black", zorder=3, lw=0)
ax.set_xticks(range(4)); ax.set_xticklabels([n for _, n in groups], fontsize=7.5); ax.set_ylabel("Confident errors (%)\n(90% set of one wrong label)")
ax.set_title("Confident errors by setting"); ax.legend(fontsize=6.3, loc="upper left"); tag(ax, "c")
ax = axs[3]
for k, n, c in MS:
    cv, cs, cvv = g(k, "liver_cohorts", "cover"); sz, ss, szv = g(k, "liver_cohorts", "size"); sz, ss, szv = sz / 100, ss / 100, szv / 100
    ax.scatter(szv, cvv, s=10, color=c, alpha=0.6, lw=0); ax.errorbar(sz, cv, xerr=ss, yerr=cs, fmt="o", color=c, ms=7, capsize=2, mec="black", mew=0.5)
ax.axhline(90, color="black", ls=":", lw=1); ax.text(0.03, 91.5, "target 90%", fontsize=7)
ax.set_xlabel("Mean set size (labels)"); ax.set_ylabel("Coverage, liver metastasis cohorts (%)")
ax.set_title("Neural models abstain (empty sets)\nunder shift"); ax.set_ylim(0, 100); tag(ax, "d")
for ax, (grp, t), l in zip(axs[4:], [("coh", "Liver cohorts (356)"), ("metliver", "MET500 liver (123)"), ("metother", "MET500 other sites (314)")], "efg"):
    for m, n, c in [("ens_mlp", "Plain ensemble", C["plain"]), ("ncc_site", "Centroid, site mixing", "#009E73"), ("proposed", "Proposed", C["proposed"])]:
        a = np.array(R[f"{m}|{grp}"]); ax.plot(a[:, 0] * 100, a[:, 1] * 100, color=c, lw=2, label=n)
    ax.axhline(2, color="black", ls=":", lw=1); ax.text(2, 2.8, "2%", fontsize=7)
    ax.set_xlabel("Cases answered (%)"); ax.set_title(t); ax.set_xlim(0, 100); ax.set_ylim(0, 32); tag(ax, l)
axs[4].set_ylabel("Confident errors\n(% of all cases)"); axs[4].legend(fontsize=6.5, loc="upper left")
save(fig, "Fig5_v4")
