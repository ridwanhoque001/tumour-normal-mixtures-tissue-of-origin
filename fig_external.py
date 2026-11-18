"""External liver-biopsy evidence, all from run 20 (GEO cohorts, MET500) and run 22 (AURORA); seed means."""
import json, numpy as np
from figstyle import *
iL = 15
def cohort(c, run="run20", liver_only=True):
    out = {m: {"lihc": [], "acc": [], "ce": []} for m in ["ens_mlp", "proposed"]}
    for s in range(5):
        d = json.load(open(f"{run}/{c}_seed{s}.json")); z = np.load(f"{run}/{c}_seed{s}.npz", allow_pickle=True)
        sel = z["coh_sel"]; mk = np.ones(sel.sum(), bool)
        if run == "run22": mk = np.array(d["cohort"]["sites"]) == "liver"
        for m in out:
            P = z[f"{m}__coh"][sel][mk].copy(); P[:, 5] += P[:, 23]; P[:, 23] = -1   # merge COAD (5) and READ (23), as in run 20
            out[m]["lihc"].append(np.mean(P.argmax(1) == iL))
            out[m]["acc"].append(np.mean(np.array(d["models"][m]["coh"]["correct"])[mk]))
            ce = d["models"][m]["coh"]["conf_err"] if run == "run20" else d["models"][m]["coh"]["C0"]["conf_err"]
            out[m]["ce"].append(np.mean(np.array(ce)[mk]))
    return {m: {k: 100 * np.mean(v) for k, v in o.items()} for m, o in out.items()}, int(mk.sum())
rows = []
for c, lab in [("crc50760", "Colorectal, GSE50760, RNA-seq"), ("crc18549", "Colorectal, GSE18549, U133 Plus 2.0"),
               ("crc159216", "Colorectal, GSE159216, HTA 2.0"), ("prad126078", "Prostate, GSE126078, RNA-seq")]:
    r, n = cohort(c); rows.append((f"{lab} ({n})", r))
r, n = cohort("aurora", "run22"); rows.append((f"Breast, AURORA, RNA-seq ({n})", r))
# MET500 liver biopsies (run 20)
out = {m: {"lihc": [], "acc": [], "ce": []} for m in ["ens_mlp", "proposed"]}
for s in range(5):
    d = json.load(open(f"run20/crc50760_seed{s}.json")); lv = np.array(d["met500_site"]) == "liver"
    for m in out:
        o = d["models"][m]["met500"]
        out[m]["lihc"].append(np.mean(np.array(o["lihc"])[lv])); out[m]["acc"].append(np.mean(np.array(o["correct"])[lv])); out[m]["ce"].append(np.mean(np.array(o["conf_err"])[lv]))
rows.append((f"Pan-cancer, MET500 liver ({int(lv.sum())})", {m: {k: 100 * np.mean(v) for k, v in o.items()} for m, o in out.items()}))
json.dump({k: v for k, v in rows}, open("figs/fig_external_values.json", "w"), indent=1)
fig, axs = plt.subplots(1, 3, figsize=(11, 4.4), sharey=True, gridspec_kw=dict(wspace=0.1))
yy = np.arange(len(rows))[::-1]
for ax, k, ttl, xl in zip(axs, ["lihc", "acc", "ce"], ["Called liver cancer", "Correct origin", "Confident errors"],
                          ["Liver biopsies called LIHC (%)", "Liver biopsies with correct origin (%)", "Confident errors (%)"]):
    for i, (lab, r) in zip(yy, rows):
        a, b = r["ens_mlp"][k], r["proposed"][k]
        ax.plot([a, b], [i, i], color=C["light"], lw=5, solid_capstyle="round", zorder=1)
        ax.scatter([a], [i], color=C["plain"], s=46, zorder=3); ax.scatter([b], [i], color=C["proposed"], s=46, zorder=3)
        fmt = "{:.1f}" if k == "ce" else "{:.0f}"
        ax.text(max(a, b) + (0.8 if k == "ce" else 2.5), i, fmt.format(a) + " to " + fmt.format(b), va="center", fontsize=7)
    if k == "ce": ax.set_xlim(-1, 36); ax.set_xticks(range(0, 31, 10))
    else: ax.set_xlim(-3, 118); ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel(xl); ax.set_title(ttl)
axs[0].set_yticks(yy); axs[0].set_yticklabels([r[0] for r in rows], fontsize=8)
axs[0].scatter([], [], color=C["plain"], label="Plain ensemble"); axs[0].scatter([], [], color=C["proposed"], label="Proposed")
axs[0].legend(fontsize=7.5, frameon=False, loc="lower right")
for a, t in zip(axs, "abc"): tag(a, t)
save(fig, "fig_external")
for lab, r in rows: print(lab, {m: {k: round(v, 1) for k, v in o.items()} for m, o in r.items()})
