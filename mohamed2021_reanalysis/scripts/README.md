# Re-analysis of the SNCA-triplication midbrain organoids (Mohamed et al. 2021, GSE186780)

This folder re-processes the organoid scRNA-seq used elsewhere in CALM. It covers:
- ambient-RNA correction and doublet removal;
- a check of the published cell-type labels;
- a new annotation, validated by markers and by TF activity.

Final figures and labels are in `results/mohamed2021_reanalysis/`.

## Why a re-analysis

The published labels on GSE186780 do not hold up for several groups, so analyses that select cells by those labels (e.g. `cluster_labels == "Neurons-DA"`) need to be revisited.

| Label in GSE186780 | Evidence | Better described as |
|---|---|---|
| `Neurons-DA` | TH in 4% of cells, NR4A2 9%, FOXA2 1% | mixed GABAergic / immature neurons |
| `Neurons-e` | SLC17A6 3%, SLC17A7 0%; GAD1 36% | GABAergic / immature neurons |
| `Oligodendrocytes` | OLIG2 1%, SOX10 0%, MBP 0%; defined by RPS24/RPL12/FTH1 (ambient-prone) | radial-glia / astrocyte-like |
| `Epithelial` | DDIT3 93%, GDF15 67% (stress genes) | stressed neural progenitors |
| `Neural Precursors` | holds most real DA-lineage cells (NR4A2, FOXA2, DDC, EN1, TH) | mixed immature neurons, ~25% DA-lineage |

**Cells with a coherent DA programme** (≥3 of TH, NR4A2, FOXA2, DDC, EN1, LMX1B, PITX3, SLC6A3), after doublet removal: **36 in the isogenic control, 1 in SNCA-triplication.** A DA-neuron comparison between genotypes is therefore not possible with this dataset.

**Design caveat:** one library per genotype, each pooling 3 organoids from one iPSC line. This is n = 1 vs n = 1, so genotype is confounded with organoid batch, and any genotype comparison is descriptive.

## Data

- GEO **GSE186780**: the two Cell Ranger raw matrices (`GSM5660930_AST23_CellRanger_outs.zip`, `GSM5660931_AST23_2KO_CellRanger_outs.zip`), unzipped, plus `GSE186780_AST23and2KO_MBO.rds.gz`.
  - The `.rds.gz` must be **gunzipped to disk** before `readRDS`; reading through `gzcon` fails.
  - Both matrices are full 10x v3 whitelists (6,794,880 barcodes), so the empty droplets are available for SoupX.
- La Manno et al. 2016 reference: GEO **GSE76381**, `GSE76381_EmbryoMoleculeCounts.cef.txt.gz`.
- CollecTRI human network: fetched once with `decoupler.get_collectri(organism="human")`, which needs `omnipath`, and saved as `decoupler/collectri_human.csv`.

## Working-directory layout

Run all scripts from one working directory:

```
<workdir>/
  data/geo/            GSE186780 files (unzipped Cell Ranger outputs + gunzipped .rds)
  data/reference_lamanno/GSE76381_EmbryoMoleculeCounts.cef.txt.gz
  figure/marker_panel.tsv   (copy from this folder)
  decoupler/collectri_human.csv
  scenic/ original/    (created by the scripts)
```

## Run order

| # | Script | Language / key packages | Purpose |
|---|---|---|---|
| 01 | `01_ambient_doublets.R` | R: Seurat 5, SoupX, scDblFinder | SoupX per library (soup from empty droplets; authors' 4,131 cells), scDblFinder per library |
| 02 | `02_hsp_panel.R` | R | HSP panel by the *authors'* labels. **Superseded by the re-annotation; kept for the record.** |
| 03 | `03_umap_doublets_figure.py` | Python: matplotlib | UMAP figures (labels, genotype, doublet score); arguments: table, output stem, tag |
| 04 | `04_reembed_singlets.R` | R: Seurat | Remove doublets; re-embed with the authors' recipe (vst 5,000 HVGs, CCA integration, PCs 1:25, UMAP) |
| 05–06 | `05_marker_dotplot_data.R`, `06_marker_dotplot.py [hybrid]` | R / Python | Marker dotplot (authors' markers marked †, plus literature markers) |
| 07–08 | `07_parse_lamanno.py`, `08_singler_lamanno.R` | Python / R: SingleR | Parse La Manno 2016; SingleR mapping |
| 09–11 | `09_hybrid_annotation.R`, `10_marker_dotplot_data_hybrid.R`, `11_hybrid_umap.py` | R / Python | **Final annotation**: reference broad class plus marker rules (documented in the 09 header) |
| 12–13 | `12_scenic_input.R`, `13_run_pyscenic.sh` | R / docker `aertslab/pyscenic:0.12.1` | pySCENIC input and run script. **Not yet run**; needs `PYSCENIC_RESOURCES` (hg38 v10 feathers + `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`) |
| 14–15 | `14_decoupler_tf.py`, `15_tf_activity_heatmap.py` | Python: decoupler 1.8 (ULM, CollecTRI) | TF activity per cell; heatmap by class |
| 16–17 | `16_feature_expression.R`, `17_publication_multipanel.py [original]` | R / Python | Publication multipanel: re-annotation (default) or the authors' labels (`original`) on the same cells and embedding |
| 18–19 | `18_export_original.R`, `19_decoupler_original.py` | R / Python | Exports from the authors' unmodified object (4,131 cells, doublets kept) |

Environments used: R 4.x with Seurat 5.5, SoupX, scDblFinder, SingleR, data.table; Python 3.12 with scanpy, anndata, decoupler 1.8, harmonypy, matplotlib (fonts: Arial).

## Main results

- **Ambient RNA:** SoupX contamination is 1.0% (SNCA-Tri) and 3.1% (isogenic). HSP90AA1 ranks ~38th in the soup, and the control library has 3× more soup, so uncorrected counts bias HSP90AA1 downward in SNCA-Tri. Use SoupX-corrected counts for HSP comparisons.
- **Doublets:** 231 called (5.6%). They have 1.5–2.2× the UMIs of kept cells of the same type and co-express incompatible markers 3–5× more often. Removing or restoring the borderline calls does not change the DA-cell counts.
- **Final classes** (isogenic / SNCA-Tri cells):

  | Class | Isogenic | SNCA-Tri |
  |---|---|---|
  | Radial glia / astrocyte-like | 1,077 | 330 |
  | GABAergic neurons | 727 | 444 |
  | Immature neurons (subtype unresolved) | 311 | 166 |
  | Neural progenitors | 371 | 98 |
  | Cycling progenitors | 118 | 38 |
  | Glutamatergic neurons | 69 | 56 |
  | DA-lineage | 31 | 1 |
  | Choroid-like (TTR-high) | 32 | 0 |
  | OPC-like | 13 | 2 |
  | Pericytes / vascular | 0 | 8 |

  Each class shows its expected regulators by decoupler/CollecTRI (`mohamed2021_tf_activity_by_class.pdf`).
- **Comparison figures:**
  - `mohamed2021_publication_multipanel.pdf`: re-annotation.
  - `mohamed2021_publication_multipanel_original.pdf`: authors' labels on the same cells and embedding.

## Consequences for existing CALM analyses

`scripts/scMINER.R`, `scripts/CALM_GenKI_organoids.ipynb` and the `GenKI_HSP90AA1_*_scMINER_GRN.R` scripts select organoid cells with `cluster_labels == "Neurons-DA"` (166 SNCA-Tri vs 235 isogenic). Those cells are not DA neurons by marker expression, so HSP90AA1 results for organoid "DA neurons" should be re-run on `results/mohamed2021_reanalysis/hybrid_labels.tsv`. The SNCA-Tri library has essentially no DA neurons.
