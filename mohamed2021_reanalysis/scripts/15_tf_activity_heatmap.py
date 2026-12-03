"""Heatmap of decoupler TF activity (CollecTRI, ULM) per hybrid class: mean per-cell activity, z-scored per TF across classes.
Boxes mark the TFs expected for each class. Output: figure/mohamed2021_tf_activity_by_class.(pdf|png)"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 0, "ytick.major.size": 0})
INK, INK2 = "#0b0b0b", "#52514e"
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f4b0a6", "#e34948", "#9b1c1f"])
m = pd.read_csv("decoupler/ulm_activity_mean_by_class.csv", index_col=0)
n = pd.read_csv("hybrid_labels.tsv", sep="\t")["class"].value_counts()
ROWS = ["DA-lineage", "GABAergic neurons", "Glutamatergic neurons", "Immature neurons (subtype unresolved)", "Neural progenitors",
        "Cycling progenitors", "Radial glia / astrocyte-like", "OPC-like", "Choroid-like (TTR-high)", "Pericytes / vascular"]
# TF groups: expected identity regulators (hub-biased TFs active everywhere, e.g. MYC, E2F4, NEUROD6, are excluded)
GROUPS = [("DA", ["NR4A2", "FOXA2", "LMX1A", "EN1", "PITX3"], ["DA-lineage"]),
          ("Midbrain GABA", ["DLX1", "DLX2", "TAL1", "GATA2", "OTX2"], ["GABAergic neurons"]),
          ("Neurogenic / Glut", ["NEUROD1", "NEUROD2", "NEUROG2"], ["Glutamatergic neurons"]),
          ("Progenitor / RG", ["SOX2", "NFIA", "NOTCH1", "SOX9"], ["Neural progenitors", "Radial glia / astrocyte-like"]),
          ("Cycling", ["E2F1", "FOXM1", "MYBL2"], ["Cycling progenitors"]),
          ("OPC", ["OLIG2", "SOX10", "NKX2-2"], ["OPC-like"]),
          ("Choroid / roof plate", ["LMX1A", "TP73"], ["Choroid-like (TTR-high)"]),
          ("Vascular", ["FOXC1", "ETS1", "TBX18"], ["Pericytes / vascular"]),
          ("Stress (ISR / UPR)", ["ATF4", "DDIT3", "ATF6", "XBP1", "NFE2L2", "HSF1"], [])]
cols, grp_of = [], []
for g, tfs, _ in GROUPS:
    for t in tfs: cols.append(t); grp_of.append(g)
A = m.loc[ROWS, cols]
Z = (A - A.mean()) / A.std(ddof=0)                      # per-TF z-score across classes
fig = plt.figure(figsize=(7.2, 3.8), facecolor="white")
ax = fig.add_axes([0.285, 0.15, 0.61, 0.56])
norm = TwoSlopeNorm(vmin=-2.2, vcenter=0, vmax=2.2)
ax.imshow(Z.values, cmap=DIV, norm=norm, aspect="auto", interpolation="nearest")
for i in range(len(ROWS) + 1): ax.axhline(i - 0.5, color="white", lw=0.8)
for j in range(len(cols) + 1): ax.axvline(j - 0.5, color="white", lw=0.8)
# group separators, headers, and expected-class boxes
start = 0
for g, tfs, exp in GROUPS:
    a, b = start, start + len(tfs) - 1
    ax.plot([a - 0.4, b + 0.4], [-0.85, -0.85], color=INK2, lw=0.7, clip_on=False)
    ax.text((a + b) / 2, -1.05, g, ha="left", va="bottom", rotation=30, fontsize=5.8)
    for e in exp:
        r = ROWS.index(e)
        ax.add_patch(Rectangle((a - 0.5, r - 0.5), len(tfs), 1, fill=False, edgecolor=INK, lw=0.9, zorder=5))
    if start: ax.axvline(start - 0.5, color="#ffffff", lw=2.2)
    start = b + 1
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=90, fontsize=5.8, fontstyle="italic")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([f"{r} ({n.get(r, 0)})" for r in ROWS], fontsize=6.2)
[s.set_visible(False) for s in ax.spines.values()]
fig.text(0.02, 0.975, "TF activity per cell type (decoupler ULM, CollecTRI; Mohamed et al. 2021 organoids, 3,900 singlets)", fontsize=7, fontweight="bold", va="top")
fig.text(0.02, 0.935, "Mean per-cell activity, z-scored per TF across cell types. Boxes: regulators expected for that cell type.\n"
         "Hub TFs active in every class (MYC, E2F4, NEUROD6) omitted.", fontsize=5.6, color=INK2, va="top", linespacing=1.3)
cax = fig.add_axes([0.915, 0.38, 0.012, 0.28])
cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=DIV), cax=cax, ticks=[-2, -1, 0, 1, 2])
cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5.2, length=1.5); cb.ax.set_title("z", fontsize=5.6, loc="left", pad=2)
fig.text(0.905, 0.32, "HSF1 targets in\nCollecTRI are\nlargely HSP genes", fontsize=4.9, color=INK2, va="top")
fig.savefig("figure/mohamed2021_tf_activity_by_class.pdf", dpi=600); fig.savefig("figure/mohamed2021_tf_activity_by_class.png", dpi=300)
Z.to_csv("decoupler/tf_activity_z_by_class.csv"); print("saved")
