from figstyle import *
from matplotlib.patches import FancyBboxPatch
fig = plt.figure(figsize=(7.4, 4.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 140); ax.set_ylim(0, 62); ax.axis("off")
def box(x, y, w, h, txt, fc="white", ec="black", fs=6.6, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.2", fc=fc, ec=ec, lw=1.2))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.35)
def arr(x1, y1, x2, y2):
    ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", color="black", lw=1.3))
ax.text(2, 59, "a", fontsize=10, fontweight="bold"); ax.text(6, 59, "Method", fontsize=8.5, fontweight="bold")
box(2, 43, 20, 11, "TCGA primary\ntumours, 33 types\n9,853 samples", fc="#DCEBF7")
box(2, 29, 20, 11, "GTEx normal tissue\n8 biopsy organs\n(training donors)", fc="#FBE3D0")
box(28, 34, 22, 16, "Tumour-normal\nmixture in silico\na x T + (1 - a) x N\na from 0.3 to 1\nre-ranked")
box(56, 34, 22, 16, "Ensemble of\n5 networks\n2,000 ranked genes\nmixup labels")
box(84, 34, 22, 16, "Split conformal\n90% sets,\ncalibrated on\nTCGA patients")
box(112, 34, 24, 16, "Biopsy output:\none label, a set,\nor empty set\n(refer)", fc="#EEEEEE")
arr(22, 48.5, 28, 44); arr(22, 34.5, 28, 40); arr(50, 42, 56, 42); arr(78, 42, 84, 42); arr(106, 42, 112, 42)
ax.text(2, 25.5, "b", fontsize=10, fontweight="bold"); ax.text(6, 25.5, "Questions and evidence", fontsize=8.5, fontweight="bold")
Q = [("Why does a plain\nmodel fail?", "Liver mixtures,\nheld-out donors;\nliver gene sets\n(Figs 2, 3)", "#FBE3D0"),
     ("Does training on\nmixtures help?", "4 GEO liver cohorts,\nMET500, AURORA\n(Fig. 4, Table 1)", "#DCEBF7"),
     ("Against prediction-\ntime correction?", "Centroid with liver\nor site mixing;\nnormals as classes\n(Fig. 5)", "#E5F2E5"),
     ("Are the sets\ntrustworthy?", "Simulated-mixture\ncalibration; twins\n(Figs 6, 7)", "#EFE3F0")]
for i, (q, e, c) in enumerate(Q):
    x = 2 + i * 34.5
    box(x, 13.5, 31, 8.5, q, fc=c, fs=6.6, bold=True)
    box(x, 0.5, 31, 11.5, e, fs=6.2)
    arr(x + 15.5, 13.5, x + 15.5, 12.2)
save(fig, "fig_design")
