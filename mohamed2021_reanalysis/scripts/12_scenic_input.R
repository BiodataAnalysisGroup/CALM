# pySCENIC input: SoupX-corrected counts of the 3,900 singlets (cells x genes CSV), pySCENIC tutorial gene filter:
# detected in >= 1% of cells and total counts >= 3 * 1% of cells.
suppressMessages({library(Matrix); library(data.table)})
H <- fread("hybrid_labels.tsv"); C <- readRDS("data/counts_raw_and_soupx.rds")$soupx
M <- cbind(C$AST23, C$Isogenic)[, H$cell]
nc <- ncol(M); keep <- Matrix::rowSums(M > 0) >= 0.01 * nc & Matrix::rowSums(M) >= 3 * 0.01 * nc
M <- M[keep, ]; cat("genes kept:", nrow(M), "cells:", ncol(M), "\n")
fwrite(data.table(cell = colnames(M), as.matrix(t(M))), "scenic/expr_soupx_singlets.csv")
fwrite(H[, .(cell, lib, class, stress_high)], "scenic/cell_meta.tsv", sep = "\t")
for (g in c("HSF1","HSF2","ATF4","ATF6","XBP1","DDIT3","NR4A2","FOXA2","LMX1A","EN1")) cat(g, g %in% rownames(M), " ")
