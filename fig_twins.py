import json, numpy as np, collections
from figstyle import *
A = json.load(open("run23/aggregate.json"))
D = [json.load(open(f"run23/aurora_seed{s}.json")) for s in range(5)]
fig = plt.figure(figsize=(9.6, 8.4)); gs = fig.add_gridspec(2, 2, wspace=0.42, hspace=0.5); axs = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
ax = axs[0]
for i, (m, n, c) in enumerate([("ens_mlp", "Plain network", C["plain"]), ("proposed", "Proposed", C["proposed"])]):
    T = collections.defaultdict(lambda: collections.defaultdict(list))
    for d in D:
        for t in d["twins"]:
            if t["model"] == m:
                for k in ["p_prim", "p_twin", "p_met"]: T[t["patient"]][k].append(t[k])
    M = np.array([[np.mean(T[p][k]) for k in ["p_prim", "p_twin", "p_met"]] for p in T]) * 100
    x = np.arange(3) + i * 3.6
    for r in M: ax.plot(x, r, color=c, alpha=0.18, lw=0.8)
    ax.plot(x, M.mean(0), "-o", color=c, lw=2.4, ms=7, label=n)
    for xx, v in zip(x, M.mean(0)): ax.text(xx, v + 3, f"{v:.0f}", ha="center", fontsize=7.5)
ax.set_xticks(list(range(3)) + [3.6, 4.6, 5.6]); ax.set_xticklabels(["Primary", "Twin", "Metastasis"] * 2, fontsize=7.5)
ax.set_ylabel("Probability of breast origin (%)"); ax.set_ylim(0, 108); ax.legend(fontsize=7, frameon=False, loc="lower left")
ax.set_title("Twin = own primary + site normal tissue\nat the metastasis's estimated mix (29 patients)"); tag(ax, "a")
ax = axs[1]
tp, tq = A["twin_ens_mlp"], A["twin_proposed"]
comp = [(tp["p_prim"] - tp["p_twin"]) * 100, (tq["p_prim"] - tq["p_twin"]) * 100]
intr = [(tp["p_twin"] - tp["p_met"]) * 100, (tq["p_twin"] - tq["p_met"]) * 100]
ax.bar([0, 1], comp, 0.55, color=C["grey"], label="explained by tissue mix\n(primary minus twin)")
ax.bar([0, 1], intr, 0.55, bottom=comp, color="#CC79A7", label="not explained by mix\n(twin minus metastasis)")
ax.axhline(0, color="black", lw=0.8); ax.set_xticks([0, 1]); ax.set_xticklabels(["Plain network", "Proposed"])
ax.set_ylabel("Drop in probability of true origin,\nprimary to metastasis (points)"); ax.legend(fontsize=6.8, frameon=False, loc="upper right")
ax.set_title("Where the confidence goes"); ax.set_ylim(-2, 28); tag(ax, "b")
ax = axs[2]; S = ["Lung", "Liver", "Brain", "Lymph node"]; bt = A["twin_by_tissue"]
ax.barh(range(len(S)), [bt[s]["dp"] * 100 for s in S], color=C["proposed"])
for i, s in enumerate(S): ax.text(max(bt[s]["dp"] * 100, 0) + 0.6, i, f"n = {bt[s]['n']}", va="center", fontsize=7)
ax.axvline(0, color="black", lw=0.8); ax.set_yticks(range(len(S))); ax.set_yticklabels(S); ax.invert_yaxis()
ax.set_xlabel("Twin minus metastasis, proposed\n(probability points)"); ax.set_title("Residual change by metastatic site"); ax.set_xlim(-2, 32); tag(ax, "c")
save(fig, "fig_twins")
