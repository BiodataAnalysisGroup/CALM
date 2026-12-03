"""Dotplot testing the authors' annotation (Mohamed et al. 2021, singlets): author groups x marker genes.
Size = % cells expressing; colour = mean expression, min-max scaled per gene across groups.
Markers the authors used are flagged with a dagger and a shaded band. Output: figure/mohamed2021_marker_dotplot.(pdf|png)"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 0, "ytick.major.size": 0})
INK, INK2 = "#0b0b0b", "#52514e"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f3ef", "#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b"])
import sys
HYB = len(sys.argv) > 1 and sys.argv[1] == "hybrid"
P = pd.read_csv("figure/marker_panel.tsv", sep="\t")
D = pd.read_csv("figure/marker_dotplot_data_hybrid.tsv" if HYB else "figure/marker_dotplot_data.tsv", sep="\t")
ROWS = (["DA-lineage", "GABAergic neurons", "Glutamatergic neurons", "Immature neurons (subtype unresolved)", "Neural progenitors", "Cycling progenitors",
         "Radial glia / astrocyte-like", "OPC-like", "Choroid-like (TTR-high)", "Pericytes / vascular", "Unassigned"] if HYB else
        ["Neurons-DA", "Neurons-e", "Neurons-i", "Neurons", "Neural Precursors", "RGa", "RGd1", "RGd2",
         "Astrocytes-1", "Astrocytes-2", "Oligodendrocytes", "Epithelial", "Other"])
genes = P.gene.tolist()
pct = D.pivot(index="group", columns="gene", values="pct").loc[ROWS, genes]
mu = np.log1p(D.pivot(index="group", columns="gene", values="mean").loc[ROWS, genes])
sc = (mu - mu.min()) / (mu.max() - mu.min()).replace(0, 1)
n = D.drop_duplicates("group").set_index("group").n.loc[ROWS]

fig = plt.figure(figsize=(7.2, 3.6), facecolor="white")
ax = fig.add_axes([0.20 if HYB else 0.135, 0.13, 0.735 if HYB else 0.80, 0.62])
# shaded bands behind the authors' own markers
for j, src in enumerate(P.source):
    if src == "authors": ax.add_patch(Rectangle((j - 0.5, -0.5), 1, len(ROWS), color="#f3e7dc", lw=0, zorder=0))
xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(len(ROWS)))
s = (pct.values / 100) * 34
ax.scatter(xx.ravel(), yy.ravel(), s=s.ravel(), c=sc.values.ravel(), cmap=SEQ, vmin=0, vmax=1, edgecolor="#9a9994", lw=0.2, zorder=3)
ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(len(ROWS) - 0.5, -0.5)
ax.set_xticks(range(len(genes)))
ax.set_xticklabels([g + ("†" if src == "authors" else "") for g, src in zip(genes, P.source)], rotation=90, fontsize=5.6, fontstyle="italic")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([f"{r} ({n[r]})" for r in ROWS], fontsize=6.2)
ax.tick_params(axis="x", pad=1.5); [ax.spines[k].set_visible(False) for k in ["left", "bottom"]]
# group headers over the columns
start = 0
for grp, sub in P.groupby("group", sort=False):
    a, b = start, start + len(sub) - 1
    ax.plot([a - 0.35, b + 0.35], [-0.95, -0.95], color=INK2, lw=0.7, clip_on=False)
    ax.text((a + b) / 2, -1.15, grp, ha="left", va="bottom", rotation=35, fontsize=5.8, color=INK)
    if start: ax.axvline(start - 0.5, color="#e6e5e1", lw=0.5, zorder=1)
    start = b + 1
fig.text(0.135, 0.965, ("Marker evidence for the hybrid annotation (La Manno 2016 reference + markers; 3,900 singlets)" if HYB else "Marker evidence for the authors' cell-type labels (Mohamed et al. 2021, 3,900 singlets, both genotypes)"),
         fontsize=7, fontweight="bold", va="top")
fig.text(0.135, 0.925, ("Rows: hybrid classes (cells). † and shaded columns: markers the authors used; others: established literature markers." if HYB else "Rows: authors' labels (cells). † and shaded columns: markers the authors used; others: established literature markers."),
         fontsize=5.6, color=INK2, va="top")
# legends: size and colour
lx = 0.945
for k, p_ in enumerate([10, 50, 100]):
    fig.text(lx + 0.02, 0.62 - k * 0.06, f"{p_}%", fontsize=5.4, va="center", color=INK2)
    fig.add_artist(plt.Line2D([lx + 0.005], [0.62 - k * 0.06], marker="o", ms=np.sqrt(p_ / 100 * 34), color="#86b6ef", mec="#9a9994", mew=0.2, transform=fig.transFigure))
fig.text(lx - 0.005, 0.68, "% cells", fontsize=5.4, color=INK2)
cax = fig.add_axes([lx, 0.18, 0.012, 0.22]); cb = fig.colorbar(mpl.cm.ScalarMappable(cmap=SEQ), cax=cax, ticks=[0, 1])
cb.set_ticklabels(["min", "max"]); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5.2, length=1.5)
cb.ax.set_title("mean\n(per gene)", fontsize=5.2, loc="left", pad=2)
stem = "figure/mohamed2021_marker_dotplot" + ("_hybrid" if HYB else "")
fig.savefig(stem + ".pdf", dpi=600); fig.savefig(stem + ".png", dpi=300)
print("saved")
