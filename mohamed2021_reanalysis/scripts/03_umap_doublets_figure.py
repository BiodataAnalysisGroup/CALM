"""Mohamed et al. 2021 midbrain organoids (GSE186780): the authors' UMAP coloured by
a  authors' cell-type labels, b  experiment (SNCA-Tri vs isogenic control), c  scDblFinder doublet score,
d  doublet fraction per cell type and genotype. Output: figure/mohamed2021_umap_doublets.(pdf|png)"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "axes.edgecolor": "#52514e",
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.color": "#52514e", "ytick.color": "#52514e", "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
INK, INK2 = "#0b0b0b", "#52514e"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f3ef", "#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b"])
GENO = {"Isogenic": ("#2a78d6", "Isogenic control"), "AST23": ("#eb6834", "SNCA triplication")}
# 13 author labels: related types share a hue family (direct labels carry identity, colour is secondary)
CT = {"Neurons-DA": "#6250d6", "Neurons-e": "#2a78d6", "Neurons-i": "#eb6834", "Neurons": "#86b6ef",
      "Astrocytes-1": "#1baf7a", "Astrocytes-2": "#8fd9bd", "RGa": "#008300", "RGd1": "#5fb35f", "RGd2": "#a8d8a8",
      "Oligodendrocytes": "#e87ba4", "Epithelial": "#eda100", "Neural Precursors": "#e34948", "Other": "#a8a7a2"}
SHORT = {"Neurons-DA": "DA", "Neurons-e": "Exc", "Neurons-i": "Inh", "Neurons": "Neur", "Astrocytes-1": "Astro1",
         "Astrocytes-2": "Astro2", "RGa": "RGa", "RGd1": "RGd1", "RGd2": "RGd2", "Oligodendrocytes": "Oligo",
         "Epithelial": "Epith", "Neural Precursors": "NPC", "Other": "Other"}

import sys
SRC = sys.argv[1] if len(sys.argv) > 1 else "figure/umap_authors_doublets.tsv"     # embedding table
OUT = sys.argv[2] if len(sys.argv) > 2 else "figure/mohamed2021_umap_doublets"      # output stem
TAG = sys.argv[3] if len(sys.argv) > 3 else "authors' UMAP"
d = pd.read_csv(SRC, sep="\t").sample(frac=1, random_state=0)   # random draw order
FW, FH = 7.2, 4.1
fig = plt.figure(figsize=(FW, FH), facecolor="white")

def fx(i): return i / FW
def fy(i): return i / FH
def umap_ax(rect):
    ax = fig.add_axes(rect); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    return ax
xr = (d.umap1.min(), d.umap1.max()); yr = (d.umap2.min(), d.umap2.max())
ASPECT = (yr[1] - yr[0]) / (xr[1] - xr[0])                         # data height / width, keeps UMAP undistorted
def fit(ax, pad=0.03):
    wx, wy = xr[1] - xr[0], yr[1] - yr[0]
    ax.set_xlim(xr[0] - pad * wx, xr[1] + pad * wx); ax.set_ylim(yr[0] - pad * wy, yr[1] + pad * wy)
def arrows(ax, L=0.22):
    bb = ax.get_position(); lx, ly = fx(L) / bb.width, fy(L) / bb.height; gx, gy = fx(0.04) / bb.width, fy(0.04) / bb.height
    kw = dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=INK2, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(lx, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw, annotation_clip=False)
    ax.annotate("", xy=(0, ly), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw, annotation_clip=False)
    ax.text(gx, -gy / 2, "UMAP1", transform=ax.transAxes, fontsize=5, color=INK2, ha="left", va="top")
    ax.text(-gx / 2, gy, "UMAP2", transform=ax.transAxes, fontsize=5, color=INK2, ha="right", va="bottom", rotation=90)
def plab(x, y, s): fig.text(x, y, s, fontsize=8, fontweight="bold", va="bottom")
def title(ax, s, sub=None, y=1.06):
    ax.text(0, y, s, transform=ax.transAxes, fontsize=7, fontweight="bold", va="bottom")
    if sub: ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=5.6, color=INK2, va="bottom")

W = fx(2.05); H = fy(2.05 * ASPECT); Y0 = 1 - fy(0.62) - H; XS = [fx(0.35), fx(2.75), fx(5.0)]
# a: authors' labels
ax = umap_ax([XS[0], Y0, W, H])
ax.scatter(d.umap1, d.umap2, s=1.2, c=d.celltype.map(CT).values, lw=0, rasterized=True)
for ct, g in d.groupby("celltype"):
    ax.text(np.median(g.umap1), np.median(g.umap2), SHORT[ct], fontsize=5.4, ha="center", va="center", fontweight="bold",
            path_effects=[pe.withStroke(linewidth=1.5, foreground="white")])
fit(ax); title(ax, "Authors' cell-type labels", f"{len(d):,} cells · 13 types · {TAG}"); arrows(ax)
plab(XS[0] - fx(0.28), Y0 + H + fy(0.22), "a")
# b: experiment
ax = umap_ax([XS[1], Y0, W, H])
ax.scatter(d.umap1, d.umap2, s=1.2, c=d.library.map(lambda x: GENO[x][0]).values, lw=0, rasterized=True)
n = d.library.value_counts()
title(ax, "Experiment (1 library per genotype)", y=1.09)
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=GENO[k][0], ms=3.5, label=f"{GENO[k][1]} ({n[k]:,})") for k in ["AST23", "Isogenic"]],
          loc="lower left", bbox_to_anchor=(-0.02, 0.975), ncol=2, frameon=False, fontsize=5.6, handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
fit(ax); arrows(ax); plab(XS[1] - fx(0.28), Y0 + H + fy(0.22), "b")
# c: doublet score (continuous only)
ax = umap_ax([XS[2], Y0, W, H])
o = d.sort_values("dbl_score")
THR = d.loc[d.dbl_class == "doublet", "dbl_score"].min() if (d.dbl_class == "doublet").any() else 0.40   # scDblFinder call threshold
sc = ax.scatter(o.umap1, o.umap2, s=1.2, c=o.dbl_score, cmap=SEQ, vmin=0, vmax=0.6, lw=0, rasterized=True)
dd = d[d.dbl_class == "doublet"]
title(ax, "Doublet score (scDblFinder)", f"scale capped at 0.6 · called if ≥ {THR:.2f} ({len(dd)} cells, {100 * len(dd) / len(d):.1f}%)"
      if len(dd) else f"scale capped at 0.6 · all cells < {THR:.2f} (doublets removed)")
cax = ax.inset_axes([0.93, 0.62, 0.03, 0.36]); cb = fig.colorbar(sc, cax=cax, ticks=[0, 0.2, round(THR, 2), 0.6], extend="max")
cb.ax.axhline(THR, color="#0b0b0b", lw=0.8)
cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5, length=1.5)
fit(ax); arrows(ax); plab(XS[2] - fx(0.28), Y0 + H + fy(0.22), "c")
# d: doublet % per cell type x genotype
ax = fig.add_axes([fx(0.85), fy(0.62), fx(6.1), Y0 - fy(0.62) - fy(0.62)])
src_d = d if (d.dbl_class == "doublet").any() else pd.read_csv("qc_cells.tsv", sep="\t").rename(columns={"cluster_labels": "celltype"})
REMOVED = not (d.dbl_class == "doublet").any()
t = src_d.assign(dbl=src_d.dbl_class == "doublet").groupby(["celltype", "library"]).dbl.agg(["mean", "size"]).reset_index()
order = t.groupby("celltype")["mean"].mean().sort_values(ascending=False).index.tolist()
x = np.arange(len(order)); bw = 0.38
for k, lib in enumerate(["Isogenic", "AST23"]):
    tt = t[t.library == lib].set_index("celltype").reindex(order)
    ax.bar(x + (k - 0.5) * bw, tt["mean"] * 100, width=bw - 0.04, color=GENO[lib][0], label=GENO[lib][1], zorder=3)
    for xi, (m, s_) in zip(x, zip(tt["mean"], tt["size"])):
        ax.text(xi + (k - 0.5) * bw, m * 100 + 0.8, f"{int(s_)}", fontsize=4.8 if s_ < 1000 else 4.8, ha="center", va="bottom", color=INK2)
ax.set_xticks(x); ax.set_xticklabels(order, rotation=35, ha="right", fontsize=6)
ax.set_ylabel("removed (%)" if REMOVED else "called doublets (%)"); ax.set_ylim(0, 50); ax.yaxis.grid(True, color="#e6e5e1", lw=0.5, zorder=0)
ax.text(0, 1.10, ("Cells removed as doublets, by author cell type (numbers: cells before removal)" if REMOVED else "Doublets by author cell type (numbers: cells per bar)"), transform=ax.transAxes, fontsize=7, fontweight="bold", va="bottom")
ax.legend(loc="upper right", frameon=False, fontsize=5.6, handlelength=1, handletextpad=0.3)
plab(fx(0.07), Y0 - fy(0.62) + fy(0.18), "d")
fig.savefig(OUT + ".pdf", dpi=600); fig.savefig(OUT + ".png", dpi=300)
print(t.pivot(index="celltype", columns="library", values="mean").mul(100).round(1).loc[order].to_string())
