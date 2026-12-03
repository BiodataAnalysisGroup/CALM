# Hybrid annotation of the organoid singlets: broad class from the La Manno 2016 reference (SingleR), refined by markers.
# Rules (first match wins): TTR>=50 UMI -> Choroid-like; >=3 DA genes -> DA-lineage; reference neuron types -> GABAergic (GAD1|GAD2)
# (GAD1|GAD2), Glutamatergic (SLC17A6|7|8), else Immature neurons (subtype unresolved: NEUROD/NHLH1 enriched, no 5-HT/ACh/OMN markers); reference RG/progenitors -> Cycling progenitors if MKI67|TOP2A, else RG/astro-like, Floor-plate progenitors,
# Neural progenitors (reference floor-plate labels merged in: FOXA2/LMX1A/CORIN rare, profile r=0.85 with neural progenitors);
# hPeric/hEndo -> Pericytes/vascular; hOPC -> OPC-like; pruned -> Unassigned. Stress is a separate flag.
suppressMessages({library(Seurat); library(data.table)})
L <- fread("lamanno_singler_labels.tsv"); L[, lamanno := fifelse(is.na(lamanno_pruned) | lamanno_pruned == "", "pruned", lamanno_pruned)]
so <- suppressMessages(suppressWarnings(UpdateSeuratObject(readRDS("data/geo/GSE186780_AST23and2KO_MBO.rds")))); DefaultAssay(so) <- "RNA"
C <- LayerData(so, layer = "counts")[, L$cell]
DA <- c("TH","NR4A2","FOXA2","DDC","EN1","LMX1B","PITX3","SLC6A3")
L[, DAn := colSums(as.matrix(C[DA, ]) > 0)]
L[, `:=`(TTR = as.numeric(C["TTR", ]), GABA = as.numeric(colSums(C[c("GAD1","GAD2"), ]) > 0), CYC = as.numeric(colSums(C[c("MKI67","TOP2A"), ]) > 0),
         GLUT = as.numeric(colSums(C[c("SLC17A6","SLC17A7","SLC17A8"), ]) > 0))]
# stress flag: per-cell mean of log-CPM for DDIT3, GDF15, ATF5; flagged if in the top 15% of the dataset
cpm <- t(t(as.matrix(C[c("DDIT3","GDF15","ATF5"), ])) / colSums(C) * 1e4)
L[, stress_score := colMeans(log1p(cpm))]; L[, stress_high := stress_score >= quantile(stress_score, 0.85)]
NEU <- c("hGaba","hNbGaba","hNbML1","hNbML5","hRN","hSert","hOMTN","hNbM","hDA0","hDA1","hDA2")
RG <- c("hRgl1","hRgl2a","hRgl2b","hRgl2c","hRgl3"); FP <- c("hProgFPM","hProgFPL"); NP <- c("hProgM","hProgBP","hNProg")
L[, class := fcase(
  TTR >= 50, "Choroid-like (TTR-high)",
  DAn >= 3, "DA-lineage",
  lamanno %in% NEU & GABA == 1, "GABAergic neurons",
  lamanno %in% NEU & GLUT == 1, "Glutamatergic neurons",
  lamanno %in% NEU, "Immature neurons (subtype unresolved)",
  lamanno %in% c(RG, FP, NP) & CYC == 1, "Cycling progenitors",
  lamanno %in% RG, "Radial glia / astrocyte-like",
  lamanno %in% c(NP, FP), "Neural progenitors",
  lamanno %in% c("hPeric","hEndo"), "Pericytes / vascular",
  lamanno == "hOPC", "OPC-like",
  default = "Unassigned")]
fwrite(L[, .(cell, lib, author, lamanno, delta, class, DAn, TTR, GABA, GLUT, CYC, stress_score, stress_high)], "hybrid_labels.tsv", sep = "\t")
cat("== Hybrid classes by genotype\n"); print(dcast(L, class ~ lib, fun.aggregate = length)[order(-(AST23 + Isogenic))])
cat("\n== Stress-high flag (% of class) by genotype\n"); print(dcast(L[, .(pct = round(100 * mean(stress_high))), by = .(class, lib)], class ~ lib, value.var = "pct"))
cat("\n== Authors label -> hybrid class (rows %)\n")
x <- L[, .N, by = .(author, class)][, pct := round(100 * N / sum(N)), by = author][order(author, -N)]; print(x[, head(.SD, 3), by = author])
