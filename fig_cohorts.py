import numpy as np
from figstyle import *
rows = [("TCGA held-out primaries", 95.0, 95.7, None, None),
        ("CPTAC-3, mostly primary (1,591)", 95.7, 96.9, 0.8, 0.5),
        ("MET500, development (437)*", 64.5, 75.2, 14.4, 3.4),
        ("POG570, in-scope (455)", 68.1, 87.7, 12.7, 1.0),
        ("AURORA-derived metastases (79)", 71.6, 90.9, 11.9, 0.5),
        ("Pancreatic metastases (71)", 38.0, 70.7, 25.1, 1.1)]
liv = [("GSE50760, RNA-seq (18)", 78.9, 5.6), ("GSE18549, U133 Plus 2.0 (25)", 14.4, 0.0), ("GSE159216, HTA 2.0 (171)", 28.4, 5.5),
       ("Pooled colorectal, 4 studies (410)", 16.2, 2.5), ("Replication bank, pooled (410)", 21.0, 1.4), ("Prostate, GSE126078 (29)", 68.6, 6.2)]
fig, ax = plt.subplots(1, 3, figsize=(14, 3.9), gridspec_kw={"width_ratios": [1, 1, 1.05]}); plt.subplots_adjust(wspace=0.08)
yy = np.arange(len(rows))[::-1]
def db(a, i, lo, hi, c1, c2):
    a.plot([lo, hi], [i, i], color=C["light"], lw=4, solid_capstyle="round", zorder=1)
    a.scatter([lo], [i], color=c1, s=40, zorder=3); a.scatter([hi], [i], color=c2, s=40, zorder=3)
for i, r in zip(yy, rows):
    db(ax[0], i, r[1], r[2], C["plain"], C["proposed"])
    if r[3] is not None: db(ax[1], i, r[3], r[4], C["plain"], C["proposed"])
    else: ax[1].text(1, i, "not recorded", va="center", fontsize=7, color=C["grey"])
for a in ax[:2]:
    a.set_yticks(yy); a.set_ylim(-0.6, len(rows) - 0.4)
ax[0].set_yticklabels([r[0] for r in rows]); ax[1].set_yticklabels([])
ax[0].set_xlabel("Accuracy (%)"); ax[0].set_title("Accuracy rises on metastases"); ax[0].set_xlim(30, 100)
ax[1].set_xlabel("Confident errors (%)"); ax[1].set_title("Confident errors fall"); ax[1].set_xlim(-1, 28)
ax[0].scatter([], [], color=C["plain"], label="Comparator (plain ensemble)"); ax[0].scatter([], [], color=C["proposed"], label="Proposed")
ax[0].legend(loc="upper left", fontsize=7)
y2 = np.arange(len(liv))[::-1]
for i, r in zip(y2, liv):
    db(ax[2], i, r[1], r[2], C["plain"], C["proposed"])
    ax[2].text(r[1] + 2, i + 0.25, f"{r[1]:.1f} to {r[2]:.1f}", fontsize=7, va="bottom")
ax[2].set_yticks(y2); ax[2].set_yticklabels([r[0] for r in liv]); ax[2].yaxis.tick_right(); ax[2].spines["right"].set_visible(True); ax[2].spines["left"].set_visible(False)
ax[2].set_xlabel("Patients falsely called liver-cancer (%)"); ax[2].set_title("Liver metastases, native-format test"); ax[2].set_xlim(-2, 90)
ax[2].axhline(2.5, color=C["grey"], lw=0.6, ls="--")
for a, t in zip(ax, "abc"): tag(a, t)
ax[0].text(0, -0.28, "*MET500 compares a single MLP. GSE131418 (196 patients) was uninformative and is not shown; it is included in both pooled rows as planned.",
           transform=ax[0].transAxes, fontsize=7, color="black")
save(fig, "fig_cohorts")
