# Per-cell log-normalised SoupX-corrected expression of marker genes (singlets), for feature UMAPs.
suppressMessages({library(Matrix); library(data.table)})
H <- fread("hybrid_labels.tsv"); C <- readRDS("data/counts_raw_and_soupx.rds")$soupx
M <- cbind(C$AST23, C$Isogenic)[, H$cell]
G <- c("TH","NR4A2","FOXA2","GAD1","SLC17A6","NEUROD6","SOX2","MKI67","AQP4","OLIG2","TTR","PDGFRB")
X <- log1p(t(t(as.matrix(M[G, ])) / Matrix::colSums(M) * 1e4))
fwrite(data.table(cell = H$cell, t(X)), "figure/feature_expression_soupx.tsv", sep = "\t")
cat("exported", length(G), "genes x", ncol(X), "cells\n")
