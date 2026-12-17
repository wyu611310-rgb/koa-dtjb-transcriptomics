## GSE255460 cartilage localization: per-library QC (sparse), pool libs to donor,
## downsample only for Harmony clustering, transfer labels to ALL donor singlets,
## donor x cluster PB. Do NOT read dense sc_counts.txt.
source("config/config.R")
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix)
  library(scDblFinder); library(SingleCellExperiment); library(harmony)
  library(edgeR); library(ggplot2)
})
set.seed(20261215)
DIR_SC <- file.path(ROOT, "05_results", "scrna")
DIR_FIG <- file.path(ROOT, "06_figures", "scrna")
DIR_TMP <- file.path(ROOT, "04_processed", "scrna_tmp_gse255460")
dir.create(DIR_SC, recursive=TRUE, showWarnings=FALSE)
dir.create(DIR_FIG, recursive=TRUE, showWarnings=FALSE)
dir.create(DIR_TMP, recursive=TRUE, showWarnings=FALSE)

MIN_FEATURES <- 200; MAX_FEATURES <- 6000; MAX_MT <- 20
MAX_CELLS_PER_DONOR_FOR_INTEGRATION <- 1500
MIN_CELLS_PER_DONOR_CLUSTER <- 10
MIN_DONORS_PER_GROUP <- 3

writeLines(c(
  "GSE255460 cell-type localization (label transfer to ALL donor singlets).",
  "Libraries pooled to donor before integration downsample / PB.",
  "Dense sc_counts.txt NOT used.",
  paste("MIN_FEATURES", MIN_FEATURES), paste("MAX_FEATURES", MAX_FEATURES), paste("MAX_MT", MAX_MT),
  paste("MAX_CELLS_PER_DONOR_FOR_INTEGRATION", MAX_CELLS_PER_DONOR_FOR_INTEGRATION),
  paste("MIN_CELLS_PER_DONOR_CLUSTER", MIN_CELLS_PER_DONOR_CLUSTER),
  paste("MIN_DONORS_PER_GROUP", MIN_DONORS_PER_GROUP)
), con=file.path(DIR_SC, "GSE255460_clusterLoc_thresholds_20261215.txt"))

memlog <- function(tag) {
  m <- tryCatch(as.numeric(system("awk '/MemAvailable/ {print $2}' /proc/meminfo", intern=TRUE)), error=function(e) NA)
  log_msg(tag, " MemAvailable_kB=", m)
}

map <- fread(file.path(DIR_SC, "GSE255460_library_to_donor_map_20261215.csv"))

# ---- 1) per-library QC, save sparse singlets ----
lib_qc <- list()
for (i in seq_len(nrow(map))) {
  row <- map[i]
  sid <- paste(row$gsm, row$library, sep="_")
  counts <- Read10X(row$path)
  seu <- CreateSeuratObject(counts=counts, project=sid, min.cells=3, min.features=200)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern="^MT-")
  n0 <- ncol(seu)
  seu <- subset(seu, subset=nFeature_RNA >= MIN_FEATURES & nFeature_RNA <= MAX_FEATURES & percent.mt <= MAX_MT)
  n1 <- ncol(seu)
  sce <- as.SingleCellExperiment(seu)
  set.seed(20261215)
  sce <- scDblFinder(sce, verbose=FALSE)
  seu$scDblFinder.class <- as.character(colData(sce)$scDblFinder.class)
  n_dbl <- sum(seu$scDblFinder.class == "doublet", na.rm=TRUE)
  seu <- subset(seu, subset=scDblFinder.class == "singlet")
  n2 <- ncol(seu)
  mat <- GetAssayData(seu, layer="counts")
  # prefix barcodes with library to avoid collision when pooling
  colnames(mat) <- paste(row$library, colnames(mat), sep="_")
  saveRDS(list(counts=mat,
               meta=data.frame(cell=colnames(mat), library=row$library, gsm=row$gsm,
                               donor=row$donor, group=row$group, stringsAsFactors=FALSE)),
          file.path(DIR_TMP, paste0(sid, "_lib_singlets.rds")))
  lib_qc[[sid]] <- data.table(sample_id=sid, gsm=row$gsm, library=row$library,
    donor=row$donor, group=row$group, n_before_qc=n0, n_after_qc=n1,
    n_doublets=n_dbl, n_singlets=n2)
  log_msg(sid, " singlets=", n2)
  memlog(paste0("after_lib_", sid))
  rm(seu, sce, counts, mat); gc(verbose=FALSE)
}
lib_qc_dt <- rbindlist(lib_qc)
fwrite(lib_qc_dt, file.path(DIR_SC, "GSE255460_clusterLoc_libQC_20261215.csv"))

# ---- 2) pool libraries -> donor singlets (sparse, one donor at a time) ----
donors <- unique(map$donor)
donor_qc <- list(); integ_list <- list()
align_cbind <- function(mats) {
  genes <- Reduce(union, lapply(mats, rownames))
  out <- lapply(mats, function(m) {
    missing <- setdiff(genes, rownames(m))
    if (length(missing)) {
      add <- Matrix(0, nrow=length(missing), ncol=ncol(m), sparse=TRUE)
      rownames(add) <- missing; colnames(add) <- colnames(m)
      m <- rbind(m, add)
    }
    m[genes, , drop=FALSE]
  })
  do.call(cbind, out)
}
for (don in donors) {
  libs <- map[donor == don]
  objs <- lapply(seq_len(nrow(libs)), function(j) {
    sid <- paste(libs$gsm[j], libs$library[j], sep="_")
    readRDS(file.path(DIR_TMP, paste0(sid, "_lib_singlets.rds")))
  })
  mats <- lapply(objs, `[[`, "counts")
  metas <- rbindlist(lapply(objs, function(o) as.data.table(o$meta)))
  mat <- align_cbind(mats)
  group <- unique(metas$group)
  stopifnot(length(group) == 1)
  saveRDS(list(counts=mat, meta=metas), file.path(DIR_TMP, paste0(don, "_donor_singlets.rds")))
  # downsample for integration only
  seu <- CreateSeuratObject(counts=mat, project=don)
  seu$donor <- don; seu$group <- group
  set.seed(20261215)
  if (ncol(seu) > MAX_CELLS_PER_DONOR_FOR_INTEGRATION) {
    seu_ds <- subset(seu, cells=sample(colnames(seu), MAX_CELLS_PER_DONOR_FOR_INTEGRATION))
  } else seu_ds <- seu
  seu_ds <- NormalizeData(seu_ds, verbose=FALSE)
  seu_ds <- FindVariableFeatures(seu_ds, nfeatures=2000, verbose=FALSE)
  integ_list[[don]] <- seu_ds
  donor_qc[[don]] <- data.table(donor=don, group=group, n_libraries=nrow(libs),
    n_singlets=ncol(mat), n_for_integration=ncol(seu_ds))
  log_msg("donor ", don, " singlets=", ncol(mat), " integ=", ncol(seu_ds))
  memlog(paste0("after_donor_", don))
  rm(objs, mats, metas, mat, seu, seu_ds); gc(verbose=FALSE)
}
donor_qc_dt <- rbindlist(donor_qc)
fwrite(donor_qc_dt, file.path(DIR_SC, "GSE255460_clusterLoc_donorQC_20261215.csv"))

# ---- 3) integrate downsampled ----
hvg <- SelectIntegrationFeatures(object.list=integ_list, nfeatures=2000)
ref <- merge(integ_list[[1]], y=integ_list[-1], add.cell.ids=names(integ_list))
rm(integ_list); gc(verbose=FALSE)
ref <- JoinLayers(ref)
VariableFeatures(ref) <- hvg
ref <- ScaleData(ref, features=hvg, verbose=FALSE)
ref <- RunPCA(ref, features=hvg, npcs=30, verbose=FALSE)
ref <- RunHarmony(ref, group.by.vars="donor", verbose=FALSE)
ref <- FindNeighbors(ref, reduction="harmony", dims=1:20)
ref <- FindClusters(ref, resolution=0.4)
ref <- RunUMAP(ref, reduction="harmony", dims=1:20)
memlog("after_integration")
ggsave(file.path(DIR_FIG, "GSE255460_clusterLoc_UMAP.pdf"),
  DimPlot(ref, reduction="umap", group.by=c("group","seurat_clusters","donor"), ncol=3), width=14, height=4)

Idents(ref) <- "seurat_clusters"
markers <- FindAllMarkers(ref, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, verbose=FALSE)
fwrite(as.data.table(markers), file.path(DIR_SC, "GSE255460_clusterLoc_markers_20261215.csv"))
avg <- AverageExpression(ref, features=c("PECAM1","PTPRC","COL2A1","ACAN","SOX9","COMP","CLU","CHI3L1","COL10A1","COL1A1","PRG4","FST"),
                         group.by="seurat_clusters")$RNA
fwrite(as.data.table(as.matrix(avg), keep.rownames="gene"),
       file.path(DIR_SC, "GSE255460_clusterLoc_keymarker_avgExpr_20261215.csv"))

# ---- 4) transfer to ALL donor singlets ----
deg <- fread(file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
all_labels <- list(); pb_cols <- list(); pb_meta <- list()
for (don in donors) {
  obj <- readRDS(file.path(DIR_TMP, paste0(don, "_donor_singlets.rds")))
  group <- unique(obj$meta$group)
  query <- CreateSeuratObject(counts=obj$counts, project=don)
  query$donor <- don; query$group <- group
  query <- NormalizeData(query, verbose=FALSE)
  anchors <- FindTransferAnchors(reference=ref, query=query, dims=1:20,
                                 reference.reduction="pca", verbose=FALSE)
  pred <- TransferData(anchorset=anchors, refdata=ref$seurat_clusters, dims=1:20, verbose=FALSE)
  query <- AddMetaData(query, metadata=pred)
  lab <- data.table(cell=colnames(query), donor=don, group=group,
                    cluster=as.character(query$predicted.id),
                    prediction_score=as.numeric(query$prediction.score.max))
  all_labels[[don]] <- lab
  mat <- GetAssayData(query, layer="counts")
  for (cl in unique(lab$cluster)) {
    idx <- which(lab$cluster == cl)
    if (length(idx) < MIN_CELLS_PER_DONOR_CLUSTER) next
    colname <- paste(don, cl, sep="__")
    pb_cols[[colname]] <- Matrix::rowSums(mat[, idx, drop=FALSE])
    pb_meta[[colname]] <- data.table(col=colname, donor=don, cluster=cl, group=group, n_cells=length(idx))
  }
  log_msg("transferred ", don, " cells=", ncol(query), " clusters=", uniqueN(lab$cluster))
  memlog(paste0("after_transfer_", don))
  rm(obj, query, anchors, pred, mat); gc(verbose=FALSE)
}
labels <- rbindlist(all_labels)
fwrite(labels, file.path(DIR_SC, "GSE255460_clusterLoc_allSinglet_labels_20261215.csv"))
chk <- merge(donor_qc_dt[, .(donor, n_singlets)], labels[, .N, by=donor], by="donor", all=TRUE)
fwrite(chk, file.path(DIR_SC, "GSE255460_clusterLoc_label_coverage_20261215.csv"))
print(chk)

meta_pb <- rbindlist(pb_meta)
if (nrow(meta_pb) == 0) stop("no PB columns")
genes <- Reduce(union, lapply(pb_cols, names))
counts_pb <- do.call(cbind, lapply(meta_pb$col, function(cn) {
  v <- pb_cols[[cn]]; out <- numeric(length(genes)); names(out) <- genes
  out[names(v)] <- as.numeric(v); out
}))
colnames(counts_pb) <- meta_pb$col
storage.mode(counts_pb) <- "integer"
fwrite(meta_pb, file.path(DIR_SC, "GSE255460_clusterLoc_donorCluster_PB_meta_20261215.csv"))
saveRDS(list(counts=counts_pb, meta=meta_pb),
        file.path(DIR_PROC, "GSE255460_clusterLoc_donorCluster_PB_20261215.rds"))

loc_rows <- list()
for (cl in unique(meta_pb$cluster)) {
  mcl <- meta_pb[cluster == cl]
  n_oa <- uniqueN(mcl[group=="OA", donor]); n_ct <- uniqueN(mcl[group=="Control", donor])
  if (n_oa < MIN_DONORS_PER_GROUP || n_ct < MIN_DONORS_PER_GROUP) {
    log_msg("cluster ", cl, " descriptive only OA=", n_oa, " Ctrl=", n_ct); next
  }
  genes_use <- intersect(deg$gene, rownames(counts_pb))
  cts <- counts_pb[genes_use, mcl$col, drop=FALSE]
  dge <- DGEList(counts=cts, samples=as.data.frame(mcl))
  dge$samples$group <- factor(mcl$group, levels=c("Control","OA"))
  keep <- filterByExpr(dge, group=dge$samples$group)
  dge <- dge[keep,, keep.lib.sizes=FALSE]
  dge <- calcNormFactors(dge)
  design <- model.matrix(~ group, data=dge$samples)
  dge <- estimateDisp(dge, design, robust=TRUE)
  fit <- glmQLFit(dge, design, robust=TRUE)
  qlf <- glmQLFTest(fit, coef="groupOA")
  tt <- as.data.table(as.data.frame(topTags(qlf, n=Inf)), keep.rownames="gene")
  tt[, `:=`(cluster=cl, n_OA_donors=n_oa, n_Control_donors=n_ct)]
  loc_rows[[cl]] <- tt
  log_msg("cluster ", cl, " n=", nrow(tt), " FDR<0.05=", sum(tt$FDR < 0.05, na.rm=TRUE))
}
if (length(loc_rows)) {
  loc <- rbindlist(loc_rows, fill=TRUE)
  loc[, adj.P.Val_tissue := p.adjust(PValue, method="BH")]
  fwrite(loc, file.path(DIR_SC, "GSE255460_clusterLoc_donorPB_DEGs_byCluster_20261215.csv"))
  fwrite(loc[adj.P.Val_tissue < 0.05], file.path(DIR_SC, "GSE255460_clusterLoc_donorPB_DEGs_sig_20261215.csv"))
  log_msg("sig tissue-FDR=", sum(loc$adj.P.Val_tissue < 0.05, na.rm=TRUE), "/", nrow(loc))
} else {
  log_msg("No cluster met MIN_DONORS_PER_GROUP for DE (Control n_donors may be only 3).")
}

saveRDS(ref, file.path(DIR_PROC, "GSE255460_clusterLoc_ref_20261215.rds"))
memlog("final")
log_msg("GSE255460 FULL DONE")
