# Marker evidence for the authors' annotation: % expressing and mean log-normalised expression per author group (singlets).
suppressMessages({library(Seurat); library(data.table)})
so <- suppressMessages(suppressWarnings(UpdateSeuratObject(readRDS("data/geo/GSE186780_AST23and2KO_MBO.rds"))))
q <- fread("qc_cells.tsv"); keep <- q[dbl_class == "singlet", cell]
DefaultAssay(so) <- "RNA"
s <- NormalizeData(CreateSeuratObject(LayerData(so, assay = "RNA", layer = "counts")[, keep], meta.data = so[[]][keep, ]), verbose = FALSE)
G <- fread("figure/marker_panel.tsv")
genes <- intersect(G$gene, rownames(s)); cat("missing:", setdiff(G$gene, rownames(s)), "\n")
X <- LayerData(s, layer = "data")[genes, ]; H <- fread("hybrid_labels.tsv"); grp <- H$class[match(colnames(s), H$cell)]
out <- rbindlist(lapply(split(seq_along(grp), grp), function(i) data.table(
  group = grp[i[1]], gene = genes, pct = Matrix::rowMeans(X[, i, drop = FALSE] > 0) * 100,
  mean = Matrix::rowMeans(expm1(X[, i, drop = FALSE])), n = length(i))))
fwrite(out, "figure/marker_dotplot_data_hybrid.tsv", sep = "\t")
