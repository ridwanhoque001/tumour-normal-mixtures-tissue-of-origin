import numpy as np
from figstyle import *
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch, Ellipse
rng = np.random.default_rng(3)
fig, ax = plt.subplots(figsize=(12, 4.8)); ax.set_xlim(0, 120); ax.set_ylim(0, 48); ax.axis("off")
def box(x, y, w, h, fc, ec="black", lw=1.0, r=1.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.3,rounding_size={r}", fc=fc, ec=ec, lw=lw))
def arrow(a, b, c="black", lw=1.6, ms=14):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=c))
def T(x, y, s, **k): ax.text(x, y, s, color=k.pop("color", "black"), **k)
# panel 1: the biopsy
box(1, 4, 27, 40, "#FBF7F2")
T(14.5, 41, "Liver biopsy of a metastasis", ha="center", fontsize=9, fontweight="bold")
ax.add_patch(Ellipse((14.5, 24), 22, 26, fc="#FFFFFF", ec="black", lw=1.0))
for _ in range(70):
    r = rng.uniform(0, 1); t = rng.uniform(0, 2 * np.pi); x = 14.5 + 9.5 * np.sqrt(r) * np.cos(t); y = 24 + 11.5 * np.sqrt(r) * np.sin(t)
    tum = (x - 11) ** 2 + (y - 26) ** 2 < 30
    ax.add_patch(Circle((x, y), 1.05 if tum else 0.9, fc=C["proposed"] if tum else "#C97B4A", ec="white", lw=0.4))
ax.add_patch(Circle((4, 8.5), 0.9, fc=C["proposed"], ec="none")); T(5.6, 8.5, "colorectal tumour cells", va="center", fontsize=7.5)
ax.add_patch(Circle((4, 6), 0.9, fc="#C97B4A", ec="none")); T(5.6, 6, "normal hepatocytes", va="center", fontsize=7.5)
# panel 2: two models
arrow((28.8, 33), (35, 33)); arrow((28.8, 15), (35, 15))
box(35, 25, 36, 17, "#FDF0E6", ec=C["plain"], lw=1.4)
T(53, 39, "Model trained on primary tumours", ha="center", fontsize=8.5, fontweight="bold")
T(53, 35, "reads a broad hepatocyte programme\n(complement, apolipoproteins, UGT and CYP)", ha="center", va="top", fontsize=7.8)
T(53, 28, "→ \"Liver cancer\", single label", ha="center", fontsize=9, fontweight="bold", color=C["plain"])
box(35, 5, 36, 17, "#E8F1F8", ec=C["proposed"], lw=1.4)
T(53, 19, "Trained on tumour + normal mixtures", ha="center", fontsize=8.5, fontweight="bold")
T(53, 15, "tumour x a + normal x (1 - a), soft labels,\nensemble of 5, conformal sets", ha="center", va="top", fontsize=7.8)
T(53, 8, "→ \"Colorectal\" (or an honest set)", ha="center", fontsize=9, fontweight="bold", color=C["proposed"])
# panel 3: dose response mini plot
ia = ax.inset_axes([0.665, 0.2, 0.12, 0.6])
x = np.array([0, 10, 20, 30, 40, 50, 60, 70]); ia.plot(x, [0.1, 28.6, 51.5, 66.3, 78, 86.2, 91.3, 95.2], "-o", ms=3, color=C["plain"], lw=1.8)
ia.plot(x, [0.1, 0.2, 0.2, 0.3, 0.5, 0.8, 1.0, 1.7], "-o", ms=3, color=C["proposed"], lw=1.8)
ia.set_xlabel("Liver mixed in (%)", fontsize=7.5); ia.set_ylabel("False liver calls (%)", fontsize=7); ia.tick_params(labelsize=7)
ia.set_title("Dose-response\n(held-out TCGA)", fontsize=8); ia.set_ylim(-3, 100)
# panel 4: numbers
box(96, 4, 23, 40, "#FFFFFF")
T(107.5, 41.5, "External liver test", ha="center", fontsize=9, fontweight="bold")
T(107.5, 39, "410 patients, 4 studies,\npre-specified", ha="center", va="top", fontsize=7)
for y0, lab, a, b in [(29, "False liver-cancer calls", "16.2%", "2.5%"), (18, "Confident errors", "19.4%", "0.4%")]:
    T(107.5, y0 + 4.5, lab, ha="center", fontsize=8.5)
    T(101, y0, a, ha="center", fontsize=13, fontweight="bold", color=C["plain"]); T(107.5, y0, "→", ha="center", fontsize=14)
    T(114, y0, b, ha="center", fontsize=13, fontweight="bold", color=C["proposed"])
T(107.5, 9.5, "Accuracy on held-out\nprimary tumours unchanged\n(95.0% vs 95.7%)", ha="center", va="center", fontsize=7.5)
save(fig, "graphical_abstract")
fig.savefig("figs/graphical_abstract.svg", bbox_inches="tight", facecolor="white")
