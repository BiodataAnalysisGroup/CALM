#!/usr/bin/env bash
# pySCENIC 0.12.1 (official aertslab docker image) on the Mohamed 2021 singlets (SoupX counts).
# grn (GRNBoost2, seed 1) -> ctx (cisTarget v10 hg38, 500bp/100bp and 10kb/10kb, v10nr_clust hgnc motif2tf) -> aucell (seed 1).
set -euo pipefail
# Run from the analysis working directory. Override with env vars if needed.
W=${SCENIC_WORK:-$(pwd)/scenic}           # holds expr_soupx_singlets.csv (from 12_scenic_input.R)
R=${PYSCENIC_RESOURCES:?set PYSCENIC_RESOURCES to the folder with feather_files/ and motif_annotations/}
D="docker run --rm -u $(id -u):$(id -g) -v $W:/work -v $R:/res aertslab/pyscenic:0.12.1"
date; echo "== grn"
$D pyscenic grn /work/expr_soupx_singlets.csv /res/motif_annotations/hs_hgnc_tfs.txt -o /work/adj_seed1.tsv --num_workers 20 --seed 1
date; echo "== ctx"
$D pyscenic ctx /work/adj_seed1.tsv \
  /res/feather_files/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  /res/feather_files/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  --annotations_fname /res/motif_annotations/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname /work/expr_soupx_singlets.csv --mode custom_multiprocessing --mask_dropouts \
  --output /work/regulons_seed1.csv --num_workers 20
date; echo "== aucell"
$D pyscenic aucell /work/expr_soupx_singlets.csv /work/regulons_seed1.csv --output /work/auc_seed1.csv --num_workers 20 --seed 1
date; echo "== done"
