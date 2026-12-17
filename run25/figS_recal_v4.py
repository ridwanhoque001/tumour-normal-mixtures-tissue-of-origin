"""Supplementary figure (former Fig. 6b), from run25 seed files via aggregate21.py-style pooling; dots are seeds."""
import json, numpy as np
from figstyle import *
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']
D = {(c, s): json.load(open(f'run25/{c}_seed{s}.json')) for c in cohs for s in range(5)}
site = np.array(D[('crc50760', 0)]['met500_site']); lv = site == 'liver'
def cov(v, g, s):
    if g == 'coh': return 100 * np.mean(sum([D[(c, s)]['models']['proposed']['coh'][v]['cover'] for c in cohs], []))
    x = D[('crc50760', s)]['models']['proposed']['test' if g == 'test' else 'met500'][v]['cover']; x = np.array(x)
    return 100 * (x.mean() if g == 'test' else x[lv].mean() if g == 'metliver' else x[~lv].mean())
V = [("C0", "Standard"), ("C2", "Simulated mixtures"), ("C3", "Composition-matched"), ("C1", "Never empty")]
G = [("test", "TCGA\nprimaries"), ("coh", "Liver\ncohorts"), ("metliver", "MET500\nliver"), ("metother", "MET500\nother")]
cols = ["#8C8C8C", "#9ECAE1", "#0072B2", "#E69F00"]; w = 0.2
fig, ax = plt.subplots(figsize=(5.2, 3.8)); out = {}
for i, ((v, n), c) in enumerate(zip(V, cols)):
    for j, (g, _) in enumerate(G):
        vals = np.array([cov(v, g, s) for s in range(5)]); out[f"{v}|{g}"] = [float(vals.mean()), float(vals.std())]
        x = j + (i - 1.5) * w; ax.bar(x, vals.mean(), w, color=c, label=n if j == 0 else None)
        ax.scatter(np.full(5, x), vals, s=5, color="black", zorder=3, lw=0)
ax.axhline(90, color="black", ls=":", lw=1); ax.axhline(85, color="black", ls="--", lw=0.8); ax.text(3.6, 86.2, "pass rule 85%", fontsize=6.5, ha="right")
ax.set_xticks(range(4)); ax.set_xticklabels([n for _, n in G], fontsize=7.5); ax.set_ylabel("Coverage of 90% sets (%), proposed")
ax.set_ylim(0, 120); ax.set_yticks(range(0, 101, 20)); ax.legend(fontsize=6.5, loc="upper center", ncol=2)
ax.set_title("Label-free recalibration does not restore\ncoverage on metastases")
save(fig, "FigS_recal_v4"); json.dump(out, open("run25/recal_cover.json", "w"), indent=1); print(out)
