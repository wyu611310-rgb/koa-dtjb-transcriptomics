## 22_scrna_synovium_stage1.R
## OA-only knee synovium scRNA: per-sample QC (SoupX if raw droplets exist, scDblFinder),
## donor-level Harmony integration, clustering, cluster markers.
## Descriptive localization only. No case-control testing. Seed 20261215.
## Usage: Rscript 03_scRNA/22_scrna_synovium_stage1.R GSE248453|GSE152805
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix); library(SoupX)
  library(scDblFinder); library(SingleCellExperiment); library(harmony)
})
source("config/config.R")
DS <- commandArgs(trailingOnly=TRUE)[1]; stopifnot(DS %in% c("GSE248453","GSE152805"))
TAG <- "20261217"
DIR_RES <- file.path(ROOT, "05_results", "scrna_synovium_20261217")
DIR_PROC <- file.path(ROOT, "04_processed", "scrna_synovium_20261217")
DIR_LOG <- file.path(ROOT, "07_logs")
for (d in c(DIR_RES, DIR_PROC)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
LOG <- file.path(DIR_LOG, paste0("scrna_synovium_", DS, "_stage1_", TAG, ".log"))
log_msg <- function(...) { m <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file=LOG, append=TRUE) }
set.seed(20261215)
MIN_FEATURES <- 200; MAX_FEATURES <- 6000; MAX_MT <- 20
log_msg("dataset=", DS, " MIN_FEATURES=", MIN_FEATURES, " MAX_FEATURES=", MAX_FEATURES, " MAX_MT=", MAX_MT)
log_msg("R ", R.version.string, "; Seurat ", packageVersion("Seurat"), "; SoupX ", packageVersion("SoupX"),
        "; scDblFinder ", packageVersion("scDblFinder"), "; harmony ", packageVersion("harmony"))

if (DS == "GSE248453") {
  RAWD <- file.path(ROOT, "02_raw_geo/scRNA/GSE248453")
  ids <- c("GSM7914562_DK1_low","GSM7914563_DK2_high","GSM7914564_DK3_low","GSM7914565_DK4_low",
           "GSM7914566_DK5_high","GSM7914567_DK6_high","GSM7914568_DK7_high","GSM7914569_DK8_low")
  samp <- data.table(id=ids, gsm=sub("_.*","",ids), donor=sub("^GSM[0-9]+_(DK[0-9]+)_.*","\\1",ids),
                     pain_group=sub(".*_","",ids))
  samp[, mtx := file.path(RAWD, paste0(id, "_matrix.mtx.gz"))]
  samp[, bc := file.path(RAWD, paste0(id, "_barcodes.tsv.gz"))]
  samp[, ft := file.path(RAWD, paste0(id, "_features.tsv.gz"))]
  samp[, raw_h5 := file.path(RAWD, paste0(id, "_raw_feature_bc_matrix.h5"))]
} else {
  RAWD <- file.path(ROOT, "02_raw_geo/scRNA/GSE152805_synovium")
  ids <- c("GSM4626763_SY_113","GSM4626764_SY_116","GSM4626765_SY_118")
  samp <- data.table(id=ids, gsm=sub("_.*","",ids), donor=sub(".*_(SY_[0-9]+)$","\\1",ids), pain_group=NA_character_)
  samp[, mtx := file.path(RAWD, paste0(id, ".matrix.mtx.gz"))]
  samp[, bc := file.path(RAWD, paste0(id, ".barcodes.tsv.gz"))]
  samp[, ft := file.path(RAWD, paste0(id, ".genes.tsv.gz"))]
  samp[, raw_h5 := NA_character_]
}

qc <- list(); objs <- list()
for (i in seq_len(nrow(samp))) {
  s <- samp[i]
  toc <- ReadMtx(mtx=s$mtx, cells=s$bc, features=s$ft, feature.column=2)
  n_input <- ncol(toc)
  soup_status <- "not_possible_no_raw_droplets"; rho <- NA_real_
  counts <- toc
  if (!is.na(s$raw_h5) && file.exists(s$raw_h5)) {
    tod <- Read10X_h5(s$raw_h5, use.names=TRUE)
    if (is.list(tod)) tod <- tod[["Gene Expression"]]
    g <- intersect(rownames(toc), rownames(tod))
    toc2 <- toc[g, ]; tod2 <- tod[g, ]
    res <- tryCatch({
      sc <- SoupChannel(tod2, toc2, calcSoupProfile=TRUE)
      tmp <- CreateSeuratObject(toc2)
      tmp <- NormalizeData(tmp, verbose=FALSE); tmp <- FindVariableFeatures(tmp, verbose=FALSE)
      tmp <- ScaleData(tmp, verbose=FALSE); tmp <- RunPCA(tmp, npcs=20, verbose=FALSE)
      tmp <- FindNeighbors(tmp, dims=1:20, verbose=FALSE); tmp <- FindClusters(tmp, resolution=0.8, verbose=FALSE)
      sc <- setClusters(sc, setNames(as.character(tmp$seurat_clusters), colnames(tmp)))
      sc <- autoEstCont(sc, doPlot=FALSE, verbose=FALSE)
      out <- adjustCounts(sc, roundToInt=TRUE)
      list(out=out, rho=mean(sc$metaData$rho))
    }, error=function(e) { log_msg(s$donor, " SoupX error: ", conditionMessage(e)); NULL })
    if (!is.null(res)) { counts <- res$out; rho <- res$rho; soup_status <- "SoupX_autoEstCont" }
    else soup_status <- "SoupX_failed_uncorrected"
    rm(tod, tod2, toc2); gc(verbose=FALSE)
  }
  seu <- CreateSeuratObject(counts=counts, project=s$donor, min.cells=3, min.features=MIN_FEATURES)
  n0 <- ncol(seu)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern="^MT-")
  seu <- subset(seu, subset=nFeature_RNA >= MIN_FEATURES & nFeature_RNA <= MAX_FEATURES & percent.mt <= MAX_MT)
  n1 <- ncol(seu)
  sce <- as.SingleCellExperiment(seu)
  set.seed(20261215)
  sce <- scDblFinder(sce, verbose=FALSE)
  seu$scDblFinder.class <- as.character(colData(sce)$scDblFinder.class)
  n_dbl <- sum(seu$scDblFinder.class == "doublet")
  seu <- subset(seu, subset=scDblFinder.class == "singlet")
  seu$donor <- s$donor; seu$gsm <- s$gsm; seu$pain_group <- s$pain_group; seu$dataset <- DS
  seu <- RenameCells(seu, add.cell.id=s$donor)
  qc[[s$donor]] <- data.table(dataset=DS, gsm=s$gsm, donor=s$donor, pain_group=s$pain_group,
    n_cells_input_filtered_matrix=n_input, ambient_correction=soup_status, soupx_rho=rho,
    n_after_min_features=n0, n_after_qc=n1, n_doublets=n_dbl, n_singlets=ncol(seu),
    median_nFeature=median(seu$nFeature_RNA), median_nCount=median(seu$nCount_RNA), median_pct_mt=median(seu$percent.mt))
  log_msg(s$donor, " input=", n_input, " soup=", soup_status, " rho=", signif(rho,3), " qc=", n1, " dbl=", n_dbl, " singlets=", ncol(seu))
  objs[[s$donor]] <- seu
  rm(sce, toc, counts); gc(verbose=FALSE)
}
qc_dt <- rbindlist(qc)
fwrite(qc_dt, file.path(DIR_RES, paste0(DS, "_synovium_QC_summary_", TAG, ".csv")))

obj <- merge(objs[[1]], y=objs[-1]); rm(objs); gc(verbose=FALSE)
obj <- JoinLayers(obj)
obj <- NormalizeData(obj, verbose=FALSE)
obj[["RNA"]] <- split(obj[["RNA"]], f=obj$donor)
obj <- FindVariableFeatures(obj, nfeatures=2000, verbose=FALSE)
obj <- JoinLayers(obj)
obj <- ScaleData(obj, verbose=FALSE)
obj <- RunPCA(obj, npcs=30, verbose=FALSE)
set.seed(20261215)
obj <- RunHarmony(obj, group.by.vars="donor", verbose=FALSE)
obj <- FindNeighbors(obj, reduction="harmony", dims=1:30, verbose=FALSE)
obj <- FindClusters(obj, resolution=0.5, random.seed=20261215, verbose=FALSE)
obj <- RunUMAP(obj, reduction="harmony", dims=1:30, seed.use=20261215, verbose=FALSE)
log_msg("integrated cells=", ncol(obj), " clusters=", length(levels(obj$seurat_clusters)))
Idents(obj) <- "seurat_clusters"
markers <- FindAllMarkers(obj, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, max.cells.per.ident=3000,
                          random.seed=20261215, verbose=FALSE)
fwrite(as.data.table(markers), file.path(DIR_RES, paste0(DS, "_synovium_cluster_markers_raw_", TAG, ".csv")))
panel <- c("PRG4","CD55","CLIC5","HBEGF","THY1","CXCL12","CD34","DKK3","PDGFRA","COL1A1","CD68","C1QA","CD14","CD163","LYZ","S100A8",
           "PECAM1","VWF","CDH5","PROX1","ACTA2","RGS5","MYH11","NOTCH3","CD3E","CD2","NKG7","MS4A1","CD79A","MZB1","JCHAIN",
           "TPSAB1","CPA3","KIT","MKI67","ADIPOQ","PLIN1","PTPRC","CLEC9A","CD1C","LAMP3","KRT19","MPZ","S100B","HBB","COL2A1","SOX9")
panel <- intersect(panel, rownames(obj))
avg <- AverageExpression(obj, features=panel, group.by="seurat_clusters", layer="data")$RNA
fwrite(as.data.table(as.matrix(avg), keep.rownames="gene"), file.path(DIR_RES, paste0(DS, "_synovium_cluster_panel_avgExpr_", TAG, ".csv")))
pct <- sapply(levels(obj$seurat_clusters), function(cl) { m <- GetAssayData(obj, layer="counts")[panel, obj$seurat_clusters==cl, drop=FALSE]; Matrix::rowMeans(m>0) })
fwrite(as.data.table(pct, keep.rownames="gene"), file.path(DIR_RES, paste0(DS, "_synovium_cluster_panel_detFrac_", TAG, ".csv")))
fwrite(as.data.table(table(cluster=obj$seurat_clusters, donor=obj$donor)), file.path(DIR_RES, paste0(DS, "_synovium_cluster_by_donor_counts_", TAG, ".csv")))
saveRDS(obj, file.path(DIR_PROC, paste0(DS, "_synovium_stage1_", TAG, ".rds")))
log_msg("stage1 done")
