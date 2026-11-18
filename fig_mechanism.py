import json, glob, numpy as np
from figstyle import *
A = [json.load(open(f)) for f in sorted(glob.glob("run17/seed?.json"))]
B = [json.load(open(f)) for f in sorted(glob.glob("run17/abl_seed?.json"))]
F = ["0.0","0.1","0.2","0.3","0.4","0.5","0.6","0.7"]; x = np.array([float(f) for f in F]) * 100
def arr(D, nm, pool, k): return np.array([[d["grid"][nm][pool][f][k] for f in F] for d in D]) * 100
fig, ax = plt.subplots(2, 2, figsize=(9.2, 7.6)); ax = ax.flatten(); plt.subplots_adjust(wspace=0.34, hspace=0.42)
lab = {"plain_ens": ("Plain ensemble", C["plain"]), "admix_generic": ("Generic admixture", C["generic"]), "proposed": ("Proposed", C["proposed"])}
for k, (a, key, ttl) in enumerate([(ax[0], "false_lihc", "False liver-cancer calls"), (ax[2], "conf_err_nonl", "Confident errors")]):
    for nm, (l, c) in lab.items():
        Y = arr(A, nm, "Liver", key)
        for yy in Y: a.plot(x, yy, "-", color=c, lw=0.6, alpha=0.35)
        a.plot(x, Y.mean(0), "-o", color=c, ms=3.5, lw=1.8, label=l)
    a.set_xlabel("Liver tissue mixed into tumour (%)"); a.set_ylabel(f"{ttl} (%)"); a.set_ylim(-2, 100); a.set_title(ttl)
ax[0].legend(loc="upper left")
ax[0].text(70, 30, "thin lines: 5 seeds", ha="right", fontsize=7, color="black")
cols = {"Liver": "black", "Spleen": "#009E73", "Lung": "#CC79A7", "Muscle": "#56B4E9"}
for pool, c in cols.items():
    Y = arr(A, "plain_ens", pool, "false_lihc"); ax[1].plot(x, Y.mean(0), "-o", color=c, ms=3.5, lw=1.8, label=pool)
ax[1].set_xlabel("Normal tissue mixed into tumour (%)"); ax[1].set_ylabel("False liver-cancer calls (%)"); ax[1].set_ylim(-2, 100)
ax[1].set_title("Specific to liver (plain ensemble)")
ax[1].text(35, 6, "Spleen, lung and muscle\nlines overlap near 0%", ha="center", fontsize=7.5); ax[1].legend(title="Normal tissue", loc="upper left", title_fontsize=7.5)
r = np.array([[np.mean([d["impute"]["plain_ens"]["0.3"][f"rand{i}"] for d in A])] for i in range(100)]).ravel() * 100
mk = np.mean([d["impute"]["plain_ens"]["0.3"]["markers"] for d in A]) * 100
full = arr(A, "plain_ens", "Liver", "false_lihc")[:, 3].mean()
rt = arr(B, "plain_ens", "Liver", "false_lihc")[:, 3].mean()
ax[3].hist(r, bins=18, color=C["light"], edgecolor="black", lw=0.5, label="100 random gene sets (21 genes)")
for v, c, ls, l in [(full, "black", "-", f"No genes removed ({full:.0f}%)"), (mk, C["plain"], "--", f"21 liver markers removed ({mk:.0f}%)"),
                    (rt, C["proposed"], ":", f"Retrained without markers ({rt:.0f}%)")]:
    ax[3].axvline(v, color=c, ls=ls, lw=1.8, label=l)
ax[3].set_xlabel("False liver-cancer calls at 30% liver (%)"); ax[3].set_ylabel("Number of gene sets"); ax[3].set_title("Marker genes: specific but small")
ax[3].legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=7, ncol=1); ax[3].set_xlim(52, 70)
for a, t in zip(ax, "abcd"): tag(a, t)
save(fig, "fig_mechanism")
