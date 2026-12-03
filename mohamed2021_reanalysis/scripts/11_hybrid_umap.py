"""Hybrid annotation on the re-embedded singlet UMAP: a  classes, b  class counts by genotype (stress-high share hatched).
Output: figure/mohamed2021_hybrid_classes.(pdf|png)"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, matplotlib.patheffects as pe
mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.6, "axes.edgecolor": "#52514e",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.color": "#52514e", "ytick.color": "#52514e"})
INK, INK2 = "#0b0b0b", "#52514e"
CLS = {"DA-lineage": ("#6250d6", "DA"), "GABAergic neurons": ("#eb6834", "GABA"), "Glutamatergic neurons": ("#2a78d6", "Glut"), "Immature neurons (subtype unresolved)": ("#86b6ef", "Immat"),
       "Neural progenitors": ("#008300", "NProg"), "Cycling progenitors": ("#a8d8a8", "Cyc"),
       "Radial glia / astrocyte-like": ("#1baf7a", "RG/Astro"), "OPC-like": ("#e87ba4", "OPC"), "Choroid-like (TTR-high)": ("#eda100", "TTR"),
       "Pericytes / vascular": ("#e34948", "Peric"), "Unassigned": ("#cfceca", "")}
E = pd.read_csv("figure/umap_singlets_reembedded.tsv", sep="\t"); H = pd.read_csv("hybrid_labels.tsv", sep="\t")
d = E.merge(H[["cell", "class", "stress_high"]], on="cell", validate="one_to_one").sample(frac=1, random_state=0)
FW, FH = 7.2, 3.3; fig = plt.figure(figsize=(FW, FH), facecolor="white")
ax = fig.add_axes([0.04, 0.12, 0.47, 0.76]); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
ax.scatter(d.umap1, d.umap2, s=1.4, c=d["class"].map(lambda c: CLS[c][0]).values, lw=0, rasterized=True)
for c, g in d.groupby("class"):
    if len(g) >= 15 and CLS[c][1]:
        ax.text(np.median(g.umap1), np.median(g.umap2), CLS[c][1], fontsize=5.6, fontweight="bold", ha="center", va="center",
                path_effects=[pe.withStroke(linewidth=1.5, foreground="white")])
ax.set_aspect("equal", adjustable="datalim")
kw = dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=INK2, shrinkA=0, shrinkB=0)
ax.annotate("", xy=(0.09, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw); ax.annotate("", xy=(0, 0.12), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw)
ax.text(0.015, -0.015, "UMAP1", transform=ax.transAxes, fontsize=5, color=INK2, va="top"); ax.text(-0.01, 0.02, "UMAP2", transform=ax.transAxes, fontsize=5, color=INK2, rotation=90, ha="right", va="bottom")
ax.text(0, 1.06, "Hybrid annotation (La Manno 2016 reference + markers)", transform=ax.transAxes, fontsize=7, fontweight="bold")
ax.text(0, 1.0, f"{len(d):,} singlets · doublets removed · re-embedded", transform=ax.transAxes, fontsize=5.6, color=INK2)
fig.text(0.01, 0.93, "a", fontsize=8, fontweight="bold")
# b: counts per class and genotype, stress-high share hatched
bx = fig.add_axes([0.70, 0.12, 0.27, 0.76])
order = [c for c in CLS if c != "Unassigned"][::-1]
t = d.groupby(["class", "library"]).agg(n=("cell", "size"), stress=("stress_high", "sum")).reset_index()
y = np.arange(len(order)); h = 0.38
for k, (lib, col, lab) in enumerate([("Isogenic", "#2a78d6", "Isogenic control"), ("AST23", "#eb6834", "SNCA triplication")]):
    tt = t[t.library == lib].set_index("class").reindex(order).fillna(0)
    yy = y + (0.5 - k) * h
    bx.barh(yy, tt.n, height=h - 0.04, color=col, label=lab, zorder=3)
    bx.barh(yy, tt.stress, height=h - 0.04, color="none", edgecolor="white", hatch="////", lw=0, zorder=4)
    for yi, v in zip(yy, tt.n): bx.text(v + 15, yi, f"{int(v)}", fontsize=5, va="center", color=INK2)
bx.set_yticks(y); bx.set_yticklabels(order, fontsize=6); bx.set_xlabel("cells"); bx.set_xlim(0, 1250)
bx.xaxis.grid(True, color="#e6e5e1", lw=0.5, zorder=0)
bx.legend(loc="lower right", frameon=False, fontsize=5.6, handlelength=1)
bx.text(0, 1.06, "Cells per class and genotype", transform=bx.transAxes, fontsize=7, fontweight="bold")
bx.text(0, 1.0, "hatched: stress-high (DDIT3/GDF15/ATF5, top 15%)", transform=bx.transAxes, fontsize=5.6, color=INK2)
fig.text(0.53, 0.93, "b", fontsize=8, fontweight="bold")
fig.savefig("figure/mohamed2021_hybrid_classes.pdf", dpi=600); fig.savefig("figure/mohamed2021_hybrid_classes.png", dpi=300); print("saved")
