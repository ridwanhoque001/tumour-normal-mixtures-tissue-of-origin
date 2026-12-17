import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C = {"plain": "#D55E00", "generic": "#E69F00", "proposed": "#0072B2", "grey": "#8C8C8C", "light": "#D9D9D9"}
plt.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold",
    "axes.labelcolor": "black", "text.color": "black", "xtick.color": "black", "ytick.color": "black",
    "axes.edgecolor": "black", "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.fontsize": 7.5, "savefig.dpi": 300, "figure.dpi": 150})
def tag(ax, s):
    ax.text(-0.16, 1.06, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left", color="black")
def save(fig, name):
    fig.savefig(f"figs/{name}.png", bbox_inches="tight", facecolor="white"); fig.savefig(f"figs/{name}.pdf", bbox_inches="tight", facecolor="white")
