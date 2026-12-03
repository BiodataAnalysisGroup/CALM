"""Publication multipanel, Mohamed et al. 2021 SNCA-triplication midbrain organoids (GSE186780), re-annotated.
a  hybrid annotation, b  authors' original labels, c  genotype (doublet-free embedding, authors' recipe)
d  marker-gene colour maps (SoupX-corrected, log-normalised)
e  marker dotplot for the hybrid classes
f  decoupler TF activity (CollecTRI, ULM), z-scored per TF; boxes = expected regulators
Output: figure/mohamed2021_publication_multipanel.(pdf|png)"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.6, "axes.edgecolor": "#52514e",
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 0, "ytick.major.size": 0,
                     "xtick.color": "#52514e", "ytick.color": "#52514e"})
INK, INK2 = "#0b0b0b", "#52514e"
SEQ = LinearSegmentedColormap.from_list("seq", ["#ecebe7", "#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b"])
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f4b0a6", "#e34948", "#9b1c1f"])
# hybrid classes: fixed colours and short labels (same as scripts/11_hybrid_umap.py)
CLS = {"DA-lineage": ("#6250d6", "DA"), "GABAergic neurons": ("#eb6834", "GABA"), "Glutamatergic neurons": ("#2a78d6", "Glut"),
       "Immature neurons (subtype unresolved)": ("#86b6ef", "Immat"), "Neural progenitors": ("#008300", "NProg"),
       "Cycling progenitors": ("#a8d8a8", "Cyc"), "Radial glia / astrocyte-like": ("#1baf7a", "RG/Astro"), "OPC-like": ("#e87ba4", "OPC"),
       "Choroid-like (TTR-high)": ("#eda100", "TTR"), "Pericytes / vascular": ("#e34948", "Peric"), "Unassigned": ("#cfceca", "")}
AUTH = {"Neurons-DA": "#6250d6", "Neurons-e": "#2a78d6", "Neurons-i": "#eb6834", "Neurons": "#86b6ef", "Astrocytes-1": "#1baf7a",
        "Astrocytes-2": "#8fd9bd", "RGa": "#008300", "RGd1": "#5fb35f", "RGd2": "#a8d8a8", "Oligodendrocytes": "#e87ba4",
        "Epithelial": "#eda100", "Neural Precursors": "#e34948", "Other": "#a8a7a2"}
AUTH_SHORT = {"Neurons-DA": "Neurons-DA", "Neurons-e": "Neurons-e", "Neurons-i": "Neurons-i", "Neurons": "Neurons", "Astrocytes-1": "Astro-1",
              "Astrocytes-2": "Astro-2", "RGa": "RGa", "RGd1": "RGd1", "RGd2": "RGd2", "Oligodendrocytes": "'Oligo'", "Epithelial": "'Epith'",
              "Neural Precursors": "NPC", "Other": "Other"}
GENO = {"Isogenic": ("#2a78d6", "Isogenic control"), "AST23": ("#eb6834", "SNCA triplication")}

import sys
MODE = sys.argv[1] if len(sys.argv) > 1 else "reanalysis"      # "original": same cells/embedding, grouped by the authors' labels
E = pd.read_csv("figure/umap_singlets_reembedded.tsv", sep="\t")
H = pd.read_csv("hybrid_labels.tsv", sep="\t")[["cell", "class"]]
F = pd.read_csv("figure/feature_expression_soupx.tsv", sep="\t")
d = E.merge(H, on="cell", validate="one_to_one").merge(F, on="cell", validate="one_to_one").sample(frac=1, random_state=0)
D = pd.read_csv("figure/marker_dotplot_data_hybrid.tsv", sep="\t"); P = pd.read_csv("figure/marker_panel.tsv", sep="\t")
Z = pd.read_csv("decoupler/tf_activity_z_by_class.csv", index_col=0)
AUTH_ORDER = ["Neurons-DA", "Neurons-e", "Neurons-i", "Neurons", "Neural Precursors", "RGa", "RGd1", "RGd2",
              "Astrocytes-1", "Astrocytes-2", "Oligodendrocytes", "Epithelial", "Other"]
if MODE == "original":
    d = d.merge(pd.read_csv("original/cells.tsv", sep="\t")[["cell", "seurat_cluster"]], on="cell", validate="one_to_one")
    D = pd.read_csv("figure/marker_dotplot_data.tsv", sep="\t")                       # authors' labels, same singlets
    acts = pd.read_csv("decoupler/ulm_activity_per_cell.csv", index_col=0)               # same per-cell TF activities
    lab = E.set_index("cell").loc[acts.index, "celltype"]
    m = acts.groupby(lab.values).mean(); Z = (m - m.mean()) / m.std(ddof=0)
    Z.to_csv("decoupler/tf_activity_z_by_author_label.csv")

FW, FH = 7.2, 8.65
fig = plt.figure(figsize=(FW, FH), facecolor="white")
def fx(i): return i / FW
def fy(i): return i / FH
def plab(x, y, s): fig.text(x, y, s, fontsize=8, fontweight="bold", va="bottom")
xr = (d.umap1.min(), d.umap1.max()); yr = (d.umap2.min(), d.umap2.max()); ASP = (yr[1] - yr[0]) / (xr[1] - xr[0])
def umap_ax(rect, arrows=True, L=0.2):
    ax = fig.add_axes(rect); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    wx, wy = xr[1] - xr[0], yr[1] - yr[0]; ax.set_xlim(xr[0] - .03 * wx, xr[1] + .03 * wx); ax.set_ylim(yr[0] - .03 * wy, yr[1] + .03 * wy)
    if arrows:
        bb = ax.get_position(); lx, ly = fx(L) / bb.width, fy(L) / bb.height; gx, gy = fx(.04) / bb.width, fy(.04) / bb.height
        kw = dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=INK2, shrinkA=0, shrinkB=0)
        ax.annotate("", xy=(lx, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw, annotation_clip=False)
        ax.annotate("", xy=(0, ly), xytext=(0, 0), xycoords="axes fraction", arrowprops=kw, annotation_clip=False)
        ax.text(gx, -gy / 2, "UMAP1", transform=ax.transAxes, fontsize=5, color=INK2, va="top")
        ax.text(-gx / 2, gy, "UMAP2", transform=ax.transAxes, fontsize=5, color=INK2, ha="right", va="bottom", rotation=90)
    return ax
def label_clusters(ax, col, short, mincells=15):
    for c, g in d.groupby(col):
        s = short.get(c, c) if isinstance(short, dict) else c
        if len(g) >= mincells and s:
            ax.text(np.median(g.umap1), np.median(g.umap2), s, fontsize=5.3, fontweight="bold", ha="center", va="center",
                    path_effects=[pe.withStroke(linewidth=1.4, foreground="white")])

# ---- row 1: three UMAPs ----
W1 = fx(2.15); H1 = fy(2.15 * ASP); Y1 = 1 - fy(0.42) - H1; X1 = [fx(0.25), fx(2.65), fx(5.05)]
ax = umap_ax([X1[0], Y1, W1, H1])
if MODE == "original":
    ax.scatter(d.umap1, d.umap2, s=0.9, c=d.celltype.map(AUTH).values, lw=0, rasterized=True)
    label_clusters(ax, "celltype", {k: v.strip("'") for k, v in AUTH_SHORT.items()})   # authors' names, abbreviated, no quotes
    ax.text(0, 1.03, "Original annotation (Mohamed et al. 2021)", transform=ax.transAxes, fontsize=7, fontweight="bold")
else:
    ax.scatter(d.umap1, d.umap2, s=0.9, c=d["class"].map(lambda c: CLS[c][0]).values, lw=0, rasterized=True)
    label_clusters(ax, "class", {k: v[1] for k, v in CLS.items()})
    ax.text(0, 1.03, "Re-annotation (this study)", transform=ax.transAxes, fontsize=7, fontweight="bold")
plab(fx(0.03), Y1 + H1 + fy(0.18), "a")
ax = umap_ax([X1[1], Y1, W1, H1]); ax.scatter(d.umap1, d.umap2, s=0.9, c=d.celltype.map(AUTH).values, lw=0, rasterized=True)
if MODE == "original":
    label_clusters(ax, "seurat_cluster", {}, mincells=15)
    ax.text(0, 1.03, "Authors' clusters (15), coloured by label", transform=ax.transAxes, fontsize=7, fontweight="bold")
else:
    label_clusters(ax, "celltype", AUTH_SHORT)
    ax.text(0, 1.03, "Original labels (Mohamed et al. 2021)", transform=ax.transAxes, fontsize=7, fontweight="bold")
plab(X1[1] - fx(0.2), Y1 + H1 + fy(0.18), "b")
ax = umap_ax([X1[2], Y1, W1, H1]); ax.scatter(d.umap1, d.umap2, s=0.9, c=d.library.map(lambda x: GENO[x][0]).values, lw=0, rasterized=True)
n = d.library.value_counts()
ax.text(0, 1.08, "Genotype (1 library each)", transform=ax.transAxes, fontsize=7, fontweight="bold")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=GENO[k][0], ms=3.2, label=f"{lab} ({n[k]:,})") for k, lab in [("AST23", "SNCA-Tri"), ("Isogenic", "Isogenic")]],
          loc="lower left", bbox_to_anchor=(-0.03, 0.975), ncol=2, frameon=False, fontsize=5.3, handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
plab(X1[2] - fx(0.2), Y1 + H1 + fy(0.18), "c")

# ---- row 2: marker colour maps, 2 x 6 ----
GENES = [("TH", "DA"), ("NR4A2", "DA"), ("FOXA2", "DA / floor plate"), ("GAD1", "GABAergic"), ("SLC17A6", "glutamatergic"), ("NEUROD6", "newborn neuron"),
         ("SOX2", "progenitor"), ("MKI67", "cycling"), ("AQP4", "astrocyte-like"), ("OLIG2", "OPC"), ("TTR", "choroid-like"), ("PDGFRB", "pericyte")]
W2 = fx(1.0); H2 = W2 * FW / FH * ASP; Y2top = Y1 - fy(0.42)
plab(fx(0.03), Y2top + fy(0.06), "d")
for k, (g, role) in enumerate(GENES):
    r, cidx = divmod(k, 6)
    ax = umap_ax([fx(0.25) + cidx * (W2 + fx(0.08)), Y2top - (r + 1) * H2 - r * fy(0.28), W2, H2], arrows=(cidx == 0), L=0.14)  # arrows on the first panel of each row
    o = d.sort_values(g); v = o[g].values; vmax = np.quantile(v[v > 0], 0.98) if (v > 0).any() else 1
    ax.scatter(o.umap1, o.umap2, s=0.35, c=v, cmap=SEQ, vmin=0, vmax=vmax, lw=0, rasterized=True)
    ax.text(0.0, 1.0, g, transform=ax.transAxes, fontsize=6, fontstyle="italic", fontweight="bold", va="bottom")
Y2bot = Y2top - 2 * H2 - fy(0.28)
cax = fig.add_axes([fx(6.78), Y2bot + fy(0.15), fx(0.06), 2 * H2 - fy(0.5)])
cb = fig.colorbar(mpl.cm.ScalarMappable(cmap=SEQ), cax=cax, ticks=[0, 1]); cb.set_ticklabels(["0", "high"])
cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5, length=1.5); cb.ax.set_title("log-norm\n(per gene)", fontsize=5, loc="left", pad=9)

# ---- row 3: dotplot ----
ROWS = AUTH_ORDER if MODE == "original" else [r for r in CLS if r != "Unassigned"]
SH = {k: v for k, v in [("Immature neurons (subtype unresolved)", "Immature neurons"), ("Radial glia / astrocyte-like", "RG / astrocyte-like"),
                        ("Choroid-like (TTR-high)", "Choroid-like (TTR)")]}
lit = P[P.source == "literature"]; genes = lit.gene.tolist()
pct = D.pivot(index="group", columns="gene", values="pct").loc[ROWS, genes]
mu = np.log1p(D.pivot(index="group", columns="gene", values="mean").loc[ROWS, genes]); scl = (mu - mu.min()) / (mu.max() - mu.min()).replace(0, 1)
Y3top = Y2bot - fy(0.68); H3 = fy(1.5)
ax = fig.add_axes([fx(1.25), Y3top - H3, fx(5.35), H3])
xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(len(ROWS)))
ax.scatter(xx.ravel(), yy.ravel(), s=(pct.values / 100 * 22).ravel(), c=scl.values.ravel(), cmap=SEQ, vmin=0, vmax=1, edgecolor="#9a9994", lw=0.15, zorder=3)
ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(len(ROWS) - 0.5, -0.5)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=5, fontstyle="italic")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([SH.get(r, r) for r in ROWS], fontsize=5.6); [s.set_visible(False) for s in ax.spines.values()]
start = 0
for grp, sub in lit.groupby("group", sort=False):
    a, b = start, start + len(sub) - 1
    ax.plot([a - 0.35, b + 0.35], [-0.85, -0.85], color=INK2, lw=0.6, clip_on=False)
    ax.text((a + b) / 2, -1.0, grp, ha="left", va="bottom", rotation=30, fontsize=5)
    if start: ax.axvline(start - 0.5, color="#e6e5e1", lw=0.5, zorder=1)
    start = b + 1
plab(fx(0.03), Y3top + fy(0.55), "e")
for k, p_ in enumerate([10, 50, 100]):
    yk = Y3top - fy(0.25) - k * fy(0.17)
    fig.add_artist(Line2D([fx(6.74)], [yk], marker="o", ms=np.sqrt(p_ / 100 * 22), color="#86b6ef", mec="#9a9994", mew=0.2, transform=fig.transFigure))
    fig.text(fx(6.82), yk, f"{p_}%", fontsize=5, va="center", color=INK2)
fig.text(fx(6.68), Y3top - fy(0.08), "% cells", fontsize=5, color=INK2)

# ---- row 4: TF activity heatmap ----
GROUPS = [("DA", ["NR4A2", "FOXA2", "LMX1A", "EN1", "PITX3"], ["DA-lineage"]),
          ("Midbrain GABA", ["DLX1", "DLX2", "TAL1", "GATA2", "OTX2"], ["GABAergic neurons"]),
          ("Neurogenic", ["NEUROD1", "NEUROD2", "NEUROG2"], ["Glutamatergic neurons"]),
          ("Progenitor / RG", ["SOX2", "NFIA", "NOTCH1", "SOX9"], ["Neural progenitors", "Radial glia / astrocyte-like"]),
          ("Cycling", ["E2F1", "FOXM1", "MYBL2"], ["Cycling progenitors"]), ("OPC", ["OLIG2", "SOX10", "NKX2-2"], ["OPC-like"]),
          ("Roof plate", ["LMX1A", "TP73"], ["Choroid-like (TTR-high)"]), ("Vascular", ["FOXC1", "ETS1", "TBX18"], ["Pericytes / vascular"]),
          ("Stress (ISR/UPR)", ["ATF4", "DDIT3", "ATF6", "XBP1", "NFE2L2", "HSF1"], [])]
cols = [t for _, tfs, _ in GROUPS for t in tfs]
Zm = Z.loc[ROWS]; Zv = np.column_stack([Zm[t].values for t in cols])
Y4top = Y3top - H3 - fy(0.95); H4 = fy(1.55)
ax = fig.add_axes([fx(1.25), Y4top - H4, fx(5.35), H4])
norm = TwoSlopeNorm(vmin=-2.2, vcenter=0, vmax=2.2)
ax.imshow(Zv, cmap=DIV, norm=norm, aspect="auto", interpolation="nearest")
for i in range(len(ROWS) + 1): ax.axhline(i - 0.5, color="white", lw=0.6)
for j in range(len(cols) + 1): ax.axvline(j - 0.5, color="white", lw=0.6)
start = 0
CLAIM = {"DA": ["Neurons-DA"], "Midbrain GABA": ["Neurons-i"], "Neurogenic": ["Neurons-e"],
         "Progenitor / RG": ["Neural Precursors", "RGa", "RGd1", "RGd2", "Astrocytes-1", "Astrocytes-2"], "OPC": ["Oligodendrocytes"]}
for g, tfs, exp in GROUPS:
    if MODE == "original": exp = CLAIM.get(g, [])
    a, b = start, start + len(tfs) - 1
    ax.plot([a - 0.4, b + 0.4], [-0.8, -0.8], color=INK2, lw=0.6, clip_on=False)
    ax.text((a + b) / 2, -0.95, g, ha="left", va="bottom", rotation=30, fontsize=5)
    for e in exp:
        r = ROWS.index(e); ax.add_patch(Rectangle((a - 0.5, r - 0.5), len(tfs), 1, fill=False, edgecolor=INK, lw=0.8, zorder=5))
    if start: ax.axvline(start - 0.5, color="white", lw=1.8)
    start = b + 1
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=90, fontsize=5, fontstyle="italic")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([SH.get(r, r) for r in ROWS], fontsize=5.6); [s.set_visible(False) for s in ax.spines.values()]
plab(fx(0.03), Y4top + fy(0.55), "f")
cax = fig.add_axes([fx(6.74), Y4top - H4 + fy(0.35), fx(0.06), fy(0.8)])
cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=DIV), cax=cax, ticks=[-2, 0, 2]); cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=5, length=1.5); cb.ax.set_title("TF activity\n(z per TF)", fontsize=5, loc="left", pad=2)
fig.canvas.draw()
sizes = []
for t in fig.findobj(mpl.text.Text):
    if t.get_text().strip() and t.get_visible(): sizes.append((round(t.get_fontsize(), 2), t.get_text()[:25].replace("\n", " ")))
sz = sorted({x for x, _ in sizes}); print("font sizes used (pt):", sz)
print("smallest:", [t for x, t in sizes if x == sz[0]][:6]); print("largest:", [t for x, t in sizes if x == sz[-1]][:6])
print(f"figure size: {FW * 25.4:.0f} x {FH * 25.4:.0f} mm")
stem = "figure/mohamed2021_publication_multipanel" + ("_original" if MODE == "original" else "")
fig.savefig(stem + ".pdf", dpi=600); fig.savefig(stem + ".png", dpi=300)
print("saved; bottom of panel f at", round((Y4top - H4) * FH, 2), "in")
