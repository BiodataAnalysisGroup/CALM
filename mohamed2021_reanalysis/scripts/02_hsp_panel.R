# SNCA-Tri vs isogenic, per author cell type: pseudobulk log2FC (CPM ratio) for the HSP panel, before vs after cleaning.
# n = 1 library per genotype (3 pooled organoids, one iPSC line each): intervals are TECHNICAL only (bootstrap over cells),
# not biological uncertainty, and no significance test is reported.
suppressMessages({library(Matrix); library(data.table)})
set.seed(1)
PANEL <- c("HSP90AA1","HSP90AB1","HSP90B1","TRAP1","HSPA1A","HSPA1B","HSPA8","HSPH1","HSPD1","HSPB1","DNAJB1","DNAJA1","DNAJA4","DNAJB6","CHORDC1","CDC37","STUB1","HSF1","SNCA","TH")
Q <- fread("qc_cells.tsv"); C <- readRDS("data/counts_raw_and_soupx.rds")
lfc <- function(Xt, Xi, g) {         # log2 ratio of pooled CPM (pseudobulk), pseudocount 0.5 CPM
  ct <- rowSums(Xt[g, , drop = FALSE]) / sum(Xt) * 1e6; ci <- rowSums(Xi[g, , drop = FALSE]) / sum(Xi) * 1e6
  log2((ct + 0.5) / (ci + 0.5)) }
rows <- list()
for (version in c("raw_all_cells", "raw_no_doublets", "soupx_no_doublets")) {
  src <- if (version == "soupx_no_doublets") C$soupx else C$raw
  for (ct in sort(unique(Q$cluster_labels))) {
    q <- Q[cluster_labels == ct & (version == "raw_all_cells" | dbl_class == "singlet")]
    ct_t <- q[library == "AST23", cell]; ct_i <- q[library == "Isogenic", cell]
    if (min(length(ct_t), length(ct_i)) < 20) next
    Xt <- src$AST23[, ct_t, drop = FALSE]; Xi <- src$Isogenic[, ct_i, drop = FALSE]
    g <- intersect(PANEL, rownames(Xt))
    est <- lfc(Xt, Xi, g)
    B <- replicate(500, lfc(Xt[, sample(ncol(Xt), replace = TRUE), drop = FALSE], Xi[, sample(ncol(Xi), replace = TRUE), drop = FALSE], g))
    rows[[length(rows) + 1]] <- data.frame(version = version, celltype = ct, gene = g, log2FC = est,
      tech_lo = apply(B, 1, quantile, 0.025), tech_hi = apply(B, 1, quantile, 0.975),
      n_cells_tri = length(ct_t), n_cells_iso = length(ct_i),
      cpm_tri = rowSums(Xt[g, , drop = FALSE]) / sum(Xt) * 1e6, cpm_iso = rowSums(Xi[g, , drop = FALSE]) / sum(Xi) * 1e6)
  }
}
R <- rbindlist(rows); fwrite(R, "hsp_panel_tri_vs_iso.tsv", sep = "\t")
w <- dcast(R[gene %in% c("HSP90AA1","HSP90AB1","SNCA")], celltype + gene ~ version, value.var = "log2FC")
print(w[order(gene, celltype)], digits = 2)
