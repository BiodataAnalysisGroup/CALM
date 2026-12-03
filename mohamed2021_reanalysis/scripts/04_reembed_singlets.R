# Remove scDblFinder-called doublets (score >= ~0.40) and rebuild the embedding with the authors' own recipe
# (Mohamed et al. workbook): per-library LogNormalize + vst 5000 HVGs, CCA anchors (FindIntegrationAnchors/IntegrateData),
# ScaleData, PCA 25, UMAP on PCs 1:25. Labels are the authors' (no re-clustering). Raw counts, no SoupX (embedding only).
suppressMessages({library(Seurat); library(data.table)})
set.seed(42)
so <- suppressMessages(suppressWarnings(UpdateSeuratObject(readRDS("data/geo/GSE186780_AST23and2KO_MBO.rds"))))
q <- fread("qc_cells.tsv"); keep <- q[dbl_class == "singlet", cell]
DefaultAssay(so) <- "RNA"
s <- CreateSeuratObject(LayerData(so, assay = "RNA", layer = "counts")[, keep], meta.data = so[[]][keep, ])
lst <- SplitObject(s, split.by = "orig.ident")
lst <- lapply(lst, function(x) FindVariableFeatures(NormalizeData(x, verbose = FALSE), selection.method = "vst", nfeatures = 5000, verbose = FALSE))
features <- SelectIntegrationFeatures(object.list = lst, nfeatures = 5000)
anc <- FindIntegrationAnchors(object.list = lst, anchor.features = features, verbose = FALSE)
mbo <- IntegrateData(anchorset = anc, verbose = FALSE)
DefaultAssay(mbo) <- "integrated"
mbo <- ScaleData(mbo, verbose = FALSE); mbo <- RunPCA(mbo, npcs = 25, verbose = FALSE)
mbo <- RunUMAP(mbo, reduction = "pca", dims = 1:25, seed.use = 42, verbose = FALSE)
u <- Embeddings(mbo, "umap")
d <- data.table(cell = colnames(mbo), umap1 = u[, 1], umap2 = u[, 2], library = mbo$orig.ident, celltype = as.character(mbo$cluster_labels))
d <- merge(d, q[, .(cell, dbl_score, dbl_class)], by = "cell")
fwrite(d, "figure/umap_singlets_reembedded.tsv", sep = "\t")
print(d[, .N, by = library]); print(table(d$celltype, d$library))
