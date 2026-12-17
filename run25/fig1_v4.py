"""Fig. 1 (v4): a, liver core biopsy of a metastasis (adapted from Facciorusso et al. 2021, Cancers 13:3062, Fig. 3B, CC BY 4.0;
cropped, rescaled and labelled); b, method; c, questions and evidence. Schematic text from fig_design.py."""
from figstyle import *
from PIL import Image
from matplotlib.patches import FancyBboxPatch
im = Image.open("/home/claude/fig1new/src/cancers-13-03062-g003.png").convert("RGB")
crop = im.crop((1720, 130, 3449, 1336))          # panel B only, original letter removed
W, H = 7.4, 7.0
fig = plt.figure(figsize=(W, H))
# ---- a: photo
axp = fig.add_axes([0.02, 0.60, 0.50, 0.36]); axp.imshow(crop); axp.set_xticks([]); axp.set_yticks([])
for s in axp.spines.values(): s.set_visible(True); s.set_linewidth(0.6)
kw = dict(fontsize=7.5, color="black", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="black", lw=0.6))
axp.annotate("Adenocarcinoma cells", xy=(420, 830), xytext=(60, 1120), arrowprops=dict(arrowstyle="-|>", color="black", lw=1.0), **kw)
axp.annotate("Normal hepatocytes", xy=(1380, 260), xytext=(950, 620), arrowprops=dict(arrowstyle="-|>", color="black", lw=1.0), **kw)
fig.text(0.02, 0.975, "a", fontsize=10, fontweight="bold"); fig.text(0.045, 0.975, "What a liver biopsy of a metastasis contains", fontsize=8.5, fontweight="bold")
fig.text(0.02, 0.585, "Adapted from Facciorusso et al. (2021), CC BY 4.0; cropped, rescaled and labelled.", fontsize=6.3)
# stacked bar: composition of the core
axb = fig.add_axes([0.62, 0.66, 0.08, 0.28])
axb.bar([0], [40], color="#7B3294", width=0.8); axb.bar([0], [60], bottom=[40], color="#F4B6C2", width=0.8)
axb.set_xlim(-0.6, 0.6); axb.set_ylim(0, 100); axb.set_xticks([]); axb.set_ylabel("Share of the core (%)", fontsize=7.5)
axb.tick_params(labelsize=7)
axb.text(0.5, 20, "  Tumour,\n  about 40%", transform=axb.transData, fontsize=7.5, va="center", ha="left")
axb.text(0.5, 70, "  Normal liver,\n  about 60%", transform=axb.transData, fontsize=7.5, va="center", ha="left")
fig.text(0.60, 0.615, "The expression profile of the\nbiopsy is a mixture of both", fontsize=7.5, va="top")
# ---- b, c: schematic (coordinates from fig_design.py)
ax = fig.add_axes([0, 0, 1, 0.56]); ax.set_xlim(0, 140); ax.set_ylim(0, 62); ax.axis("off")
def box(x, y, w, h, txt, fc="white", ec="black", fs=6.8, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.2", fc=fc, ec=ec, lw=1.2))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.35)
def arr(x1, y1, x2, y2):
    ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", color="black", lw=1.3))
ax.text(2, 59, "b", fontsize=10, fontweight="bold"); ax.text(6, 59, "Method", fontsize=8.5, fontweight="bold")
box(2, 43, 20, 11, "TCGA primary\ntumours, 33 types\n9,853 samples", fc="#DCEBF7")
box(2, 29, 20, 11, "GTEx normal tissue\n8 biopsy organs\n(training donors)", fc="#FBE3D0")
box(28, 34, 22, 16, "Tumour-normal\nmixture in silico\na x T + (1 - a) x N\na from 0.3 to 1\nre-ranked")
box(56, 34, 22, 16, "Ensemble of\n5 networks\n2,000 ranked genes\nmixup labels")
box(84, 34, 22, 16, "Split conformal\n90% sets,\ncalibrated on\nTCGA patients")
box(112, 34, 24, 16, "Biopsy output:\none label, a set,\nor empty set\n(refer)", fc="#EEEEEE")
arr(22, 48.5, 28, 44); arr(22, 34.5, 28, 40); arr(50, 42, 56, 42); arr(78, 42, 84, 42); arr(106, 42, 112, 42)
ax.text(2, 25.5, "c", fontsize=10, fontweight="bold"); ax.text(6, 25.5, "Questions and evidence", fontsize=8.5, fontweight="bold")
Q = [("Why does a plain\nmodel fail?", "Liver mixtures,\nheld-out donors;\nliver gene sets\n(Figs 2, 3)", "#FBE3D0"),
     ("Does training on\nmixtures help?", "4 GEO liver cohorts,\nMET500, AURORA\n(Fig. 4, Table 1)", "#DCEBF7"),
     ("Against prediction-\ntime correction?", "Centroid with liver\nor site mixing;\nnormals as classes\n(Fig. 5)", "#E5F2E5"),
     ("Are the sets\ntrustworthy?", "Simulated-mixture\ncalibration; twins\n(Figs 6, 7)", "#EFE3F0")]
for i, (q, e, c) in enumerate(Q):
    x = 2 + i * 34.5
    box(x, 13.5, 31, 8.5, q, fc=c, bold=True); box(x, 0.5, 31, 11.5, e, fs=6.5); arr(x + 15.5, 13.5, x + 15.5, 12.2)
fig.savefig("figs/Fig1_v4.png", dpi=300, facecolor="white"); fig.savefig("figs/Fig1_v4.pdf", facecolor="white")
