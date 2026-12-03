# Reference mapping of the organoid singlets onto La Manno 2016 human embryonic ventral midbrain (SingleR, Wilcoxon markers).
# Both sides log-normalised (log2 of counts per 10k + 1). Pruned labels (low delta vs runner-up) are kept as NA = unassigned.
suppressMessages({library(Seurat); library(SingleR); library(Matrix); library(data.table)})
ln <- function(C) { C <- as(C, "CsparseMatrix"); C@x <- log2(C@x / rep(colSums(C), diff(C@p)) * 1e4 + 1); C }
R <- as(readMM("data/reference_lamanno/parsed/matrix.mtx"), "CsparseMatrix")
rownames(R) <- readLines("data/reference_lamanno/parsed/genes.tsv"); rl <- fread("data/reference_lamanno/parsed/cells.tsv")
so <- suppressMessages(suppressWarnings(UpdateSeuratObject(readRDS("data/geo/GSE186780_AST23and2KO_MBO.rds")))); DefaultAssay(so) <- "RNA"
q <- fread("qc_cells.tsv"); keep <- q[dbl_class == "singlet", cell]
Q <- LayerData(so, layer = "counts")[, keep]
g <- intersect(rownames(Q), rownames(R)); cat("shared genes:", length(g), "\n")
pred <- SingleR(test = ln(Q[g, ]), ref = ln(R[g, ]), labels = rl$cell_type, de.method = "wilcox", de.n = 30)
out <- data.table(cell = keep, lamanno = pred$labels, lamanno_pruned = pred$pruned.labels, delta = pred$delta.next,
                  author = as.character(so$cluster_labels[keep]), lib = so$orig.ident[keep])
fwrite(out, "lamanno_singler_labels.tsv", sep = "\t")
cat("pruned (unassigned):", sum(is.na(out$lamanno_pruned)), "of", nrow(out), "\n")
print(out[, .N, by = lamanno_pruned][order(-N)])
