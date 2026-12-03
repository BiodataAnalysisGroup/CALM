# Inputs for the 'original object' mirror figure: the authors' 4,131 cells (doublets kept), their UMAP and labels, raw counts (no SoupX).
suppressMessages({library(Seurat); library(data.table); library(Matrix)})
so <- suppressMessages(suppressWarnings(UpdateSeuratObject(readRDS("data/geo/GSE186780_AST23and2KO_MBO.rds")))); DefaultAssay(so) <- "RNA"
C <- LayerData(so, layer = "counts"); u <- Embeddings(so, "umap")
meta <- data.table(cell = colnames(so), umap1 = u[, 1], umap2 = u[, 2], library = so$orig.ident,
                   celltype = as.character(so$cluster_labels), singler_hpca = as.character(so$SingleR.labels.hpca))
fwrite(meta, "original/cells.tsv", sep = "\t")
G <- c("TH","NR4A2","FOXA2","GAD1","SLC17A6","NEUROD6","SOX2","MKI67","AQP4","OLIG2","TTR","PDGFRB")
X <- log1p(t(t(as.matrix(C[G, ])) / colSums(C) * 1e4)); fwrite(data.table(cell = colnames(so), t(X)), "original/feature_expression_raw.tsv", sep = "\t")
P <- fread("figure/marker_panel.tsv"); genes <- intersect(P$gene, rownames(C))
L <- log1p(t(t(as.matrix(C[genes, ])) / colSums(C) * 1e4)); grp <- meta$celltype
out <- rbindlist(lapply(split(seq_along(grp), grp), function(i) data.table(group = grp[i[1]], gene = genes,
  pct = rowMeans(L[, i, drop = FALSE] > 0) * 100, mean = rowMeans(expm1(L[, i, drop = FALSE])), n = length(i))))
fwrite(out, "original/marker_dotplot_data.tsv", sep = "\t")
nc <- ncol(C); keep <- rowSums(C > 0) >= 0.01 * nc & rowSums(C) >= 3 * 0.01 * nc
fwrite(data.table(cell = colnames(C), as.matrix(t(C[keep, ]))), "original/expr_raw_all_cells.csv")
cat("cells", nc, "| genes for TF scoring", sum(keep), "\n"); print(sort(table(meta$singler_hpca), decreasing = TRUE))
