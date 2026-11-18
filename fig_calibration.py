import json, numpy as np
from figstyle import *
d = json.load(open("run16/b2_results.json"))
MD = [("ens_mlp", "Plain ensemble", C["plain"]), ("admix_generic", "Generic admixture", C["generic"]), ("proposed", "Proposed", C["proposed"])]
ML = {"M0": "TCGA primaries\n(no target labels)", "M1": "Pooled metastases\n(labelled)", "M2": "Per biopsy site\n(labelled)"}
g = lambda nm, m, k: np.array([d[f"seed{s}/{nm}/{m}"][k] for s in range(5)])
fig, ax = plt.subplots(1, 3, figsize=(14, 4)); plt.subplots_adjust(wspace=0.32)
x = np.arange(3); w = 0.26
for i, (nm, l, c) in enumerate(MD):
    v = [g(nm, m, "cov").mean() for m in ML]; ax[0].bar(x + (i - 1) * w, v, w, color=c, label=l)
    vs = [g(nm, m, "worst_site_cov").mean() for m in ML]; ax[0].scatter(x + (i - 1) * w, vs, marker="_", s=120, color="black", zorder=3)
ax[0].axhline(0.9, color="black", ls="--", lw=1); ax[0].text(-0.45, 0.92, "target 0.90", ha="left", fontsize=7.5)
ax[0].set_xticks(x); ax[0].set_xticklabels(ML.values(), fontsize=7.5); ax[0].set_ylabel("Coverage on MET500"); ax[0].set_ylim(0, 1.3); ax[0].set_yticks([0,0.2,0.4,0.6,0.8,1.0])
ax[0].set_title("Coverage by calibration source"); ax[0].legend(loc="upper left", fontsize=7, ncol=3); ax[0].text(0.02, 0.83, "black tick: worst biopsy site", transform=ax[0].transAxes, fontsize=7)
for nm, l, c in MD:
    cv = [g(nm, m, "cov").mean() for m in ML]; sz = [g(nm, m, "size").mean() for m in ML]
    ax[1].plot(sz, cv, "-o", color=c, label=l, lw=1.6)
    if nm != "admix_generic":
      for m, a_, b_ in zip(ML, sz, cv): ax[1].annotate(m, (a_, b_), textcoords="offset points", xytext=(4, -10), fontsize=6.5)
ax[1].axhline(0.9, color="black", ls="--", lw=1); ax[1].set_xlabel("Mean prediction-set size (of 33 classes)"); ax[1].set_ylabel("Coverage")
ax[1].set_title("Valid coverage costs wide sets"); ax[1].set_ylim(0.4, 1.0)
ax[1].text(0.98, 0.04, "M0 TCGA-calibrated, M1 pooled MET500,\nM2 per site; M1 and M2 need labelled metastases", transform=ax[1].transAxes, ha="right", fontsize=6.8)
sites = ["liver", "lung", "skin", "soft_tissue", "lymph_node", "bone_marrow"]; SN = ["Liver", "Lung", "Skin", "Soft tissue", "Lymph node", "Bone marrow"]
yy = np.arange(len(sites))[::-1]
for i, (nm, l, c) in enumerate(MD):
    v = [np.mean([d[f"seed{s}/{nm}/M0"]["by_site"][st] for s in range(5)]) for st in sites]
    ax[2].scatter(v, yy, color=c, s=40, label=l, zorder=3)
for i in yy: ax[2].axhline(i, color=C["light"], lw=0.6, zorder=0)
ax[2].axvline(0.9, color="black", ls="--", lw=1); ax[2].set_yticks(yy); ax[2].set_yticklabels(SN); ax[2].set_xlim(0, 1)
ax[2].set_xlabel("Coverage, TCGA-calibrated sets (M0)"); ax[2].set_title("Coverage fails most in liver"); ax[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=7)
for a, t in zip(ax, "abc"): tag(a, t)
save(fig, "fig_calibration")
