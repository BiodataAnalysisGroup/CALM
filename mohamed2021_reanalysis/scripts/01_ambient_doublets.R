# Mohamed et al. 2021 (GSE186780): ambient RNA (SoupX, DecontX cross-check) and doublets (scDblFinder) per library.
# Cells = the authors' 4,131 post-QC barcodes; empty droplets from the deposited raw matrices define the soup.
suppressMessages({library(Seurat); library(SoupX); library(scDblFinder); library(SingleCellExperiment); library(Matrix); library(data.table)})
set.seed(1)
g <- "data/geo"
LIB <- list(AST23 = list(dir = file.path(g, "GSM5660930_AST23_CellRanger_outs/AST23_CellRanger_outs"), mtx = "matrix.mtx.gz", bc = "barcodes.tsv.gz", ft = "features.tsv.gz", prefix = "AST23"),
            Isogenic = list(dir = file.path(g, "GSM5660931_AST23_2KO_CellRanger_outs/AST23_2KO_CellRanger_outs"), mtx = "Control_raw_matrix.mtx.gz", bc = "Control_raw_barcodes.tsv.gz", ft = "Control_raw_features.tsv.gz", prefix = "Isogenic"))
so <- readRDS(file.path(g, "GSE186780_AST23and2KO_MBO.rds")); so <- suppressMessages(suppressWarnings(UpdateSeuratObject(so)))
meta <- so[[]]; meta$cell <- colnames(so)
PANEL <- c("SNCA","HSP90AA1","HSP90AB1","HSP90B1","TRAP1","HSPA1A","HSPA1B","HSPA8","HSPH1","HSPD1","HSPB1","DNAJB1","DNAJA1","DNAJA4","DNAJB6","CHORDC1","CDC37","STUB1","HSF1","TH")
out_meta <- list(); soup_tab <- list(); corrected <- list(); raw_cells <- list()
for (lib in names(LIB)) {
  L <- LIB[[lib]]
  X <- readMM(file.path(L$dir, L$mtx)); X <- as(X, "CsparseMatrix")
  rd <- function(f) read.delim(if (grepl("\\.gz$", f)) gzfile(f) else f, header = FALSE, stringsAsFactors = FALSE)
  ft <- rd(file.path(L$dir, L$ft)); bc <- rd(file.path(L$dir, L$bc))$V1
  rownames(X) <- make.unique(ft$V2); colnames(X) <- bc
  m <- meta[meta$orig.ident == lib, ]
  cell_bc <- sub(paste0("^", L$prefix, "_"), "", m$cell)
  stopifnot(all(cell_bc %in% colnames(X)))
  Xc <- X[, cell_bc]
  # check the authors' cells carry the same counts as the raw matrix
  stopifnot(all.equal(as.numeric(colSums(Xc)), as.numeric(m$nCount_RNA), tolerance = 1e-6) == TRUE)
  # SoupX: table of droplets = all barcodes; toc = authors' cells; clusters = authors' labels
  sc <- SoupChannel(tod = X[, colSums(X) > 0], toc = Xc, calcSoupProfile = TRUE)
  sc <- setClusters(sc, setNames(as.character(m$cluster_labels), cell_bc))
  sc <- autoEstCont(sc, doPlot = FALSE, verbose = FALSE)
  rho <- sc$fit$rhoEst
  adj <- adjustCounts(sc, roundToInt = TRUE)
  sp <- sc$soupProfile; sp$gene <- rownames(sp); sp$rank <- rank(-sp$est)
  soup_tab[[lib]] <- data.frame(library = lib, sp[intersect(PANEL, rownames(sp)), c("gene","est","counts","rank")])
  # doublets on the uncorrected counts of called cells (scDblFinder expects raw counts), using authors' clusters
  sce <- SingleCellExperiment(list(counts = Xc)); sce$cluster <- as.character(m$cluster_labels)
  sce <- scDblFinder(sce, clusters = "cluster", verbose = FALSE)
  mm <- data.frame(cell = m$cell, library = lib, cluster_labels = m$cluster_labels, nCount = m$nCount_RNA,
                   soupx_rho = rho, dbl_class = sce$scDblFinder.class, dbl_score = sce$scDblFinder.score)
  out_meta[[lib]] <- mm
  colnames(adj) <- m$cell; colnames(Xc) <- m$cell
  corrected[[lib]] <- adj; raw_cells[[lib]] <- Xc
  message(lib, ": cells=", ncol(Xc), " SoupX rho=", round(rho, 3), " doublets=", sum(sce$scDblFinder.class == "doublet"))
}
M <- rbindlist(out_meta); fwrite(M, "qc_cells.tsv", sep = "\t")
fwrite(rbindlist(soup_tab), "soup_profile_panel.tsv", sep = "\t")
saveRDS(list(raw = raw_cells, soupx = corrected), "data/counts_raw_and_soupx.rds")
print(M[, .(cells = .N, rho = soupx_rho[1], doublets = sum(dbl_class == "doublet"), dbl_pct = round(100 * mean(dbl_class == "doublet"), 1)), by = library])
print(M[, .(doublet_pct = round(100 * mean(dbl_class == "doublet"), 1), n = .N), by = .(library, cluster_labels)][order(cluster_labels, library)])
