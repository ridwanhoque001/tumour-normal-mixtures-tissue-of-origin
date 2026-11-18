"""Figure for run 14: false LIHC calls in colorectal cancer liver metastases (native-format data).
Solid black text and axes. Reads run14/aggregate.json (our frozen model) and rep14/replication_aggregate.json."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "axes.edgecolor": "black", "axes.linewidth": 1.0})
A = json.load(open("run14/aggregate.json")); Rp = json.load(open("rep14/replication_aggregate.json"))
studies = [("crc50760", "GSE50760\nRNA-seq"), ("crc18549", "GSE18549\nU133+2"), ("crc131418", "GSE131418*\ncustom\narray"), ("crc159216", "GSE159216\nHTA 2.0")]
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.5), gridspec_kw={"width_ratios": [1.1, 1]})

ax = axes[0]
x = 0
ticks, labs = [], []
for key, lab in studies + [("pooled", "Pooled\n(all 4)")]:
    blk = A["primary_crc_liver_pooled"] if key == "pooled" else A["primary_crc_liver_by_study"][key]
    for j, (m, col) in enumerate((("ens_mlp", "#bdbdbd"), ("proposed", "#222222"))):
        e = blk["lihc"][m]
        ax.bar(x + j * 0.38, e["est"] * 100, 0.36, color=col, edgecolor="black", linewidth=0.8,
               yerr=[[ (e["est"] - e["lo"]) * 100], [(e["hi"] - e["est"]) * 100]], ecolor="black", capsize=2)
    ticks.append(x + 0.19); labs.append(lab); x += 1.2
ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=6.8)
ax.set_ylabel("False LIHC calls (% of patients)"); ax.set_ylim(0, 100)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor="#bdbdbd", edgecolor="black", label="Plain ensemble of 5"), Patch(facecolor="#222222", edgecolor="black", label="Proposed (5)")], frameon=False, fontsize=7.5, loc="upper right")
ax.set_title("a  Frozen model, our code", loc="left", fontsize=9, fontweight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)

ax = axes[1]
x = 0; ticks, labs = [], []
for key, lab in studies + [("pooled", "Pooled\n(all 4)")]:
    blk = Rp["crc_liver_pooled"] if key == "pooled" else Rp["crc_liver_by_study"][key]
    for j, (m, col) in enumerate((("plain", "#bdbdbd"), ("organ_admix_mixup", "#222222"))):
        e = blk["lihc"][m]
        ax.bar(x + j * 0.38, e["est"] * 100, 0.36, color=col, edgecolor="black", linewidth=0.8,
               yerr=[[(e["est"] - e["lo"]) * 100], [(e["hi"] - e["est"]) * 100]], ecolor="black", capsize=2)
    ticks.append(x + 0.19); labs.append(lab); x += 1.2
ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=6.8)
ax.set_ylim(0, 100); ax.set_yticklabels([])
ax.set_title("b  Replication, protocol-v1 bank", loc="left", fontsize=9, fontweight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.text(0.5, 0.005, "* GSE131418: every sample is called LGG by every model (probe-level custom array); not informative, shown for completeness.", ha="center", fontsize=7, color="black")
plt.tight_layout(rect=(0, 0.04, 1, 1))
plt.savefig("fig21_liver_native.png", dpi=300); plt.savefig("fig21_liver_native.pdf")
print("saved")
