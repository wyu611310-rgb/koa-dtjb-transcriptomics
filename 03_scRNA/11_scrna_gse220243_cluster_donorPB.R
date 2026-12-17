## GSE220243 cartilage cell-type localization (memory-safe, labels transferred to ALL singlets)
## 1) Per-sample QC + scDblFinder; save sparse singlet counts to disk
## 2) Downsample ONLY to learn Harmony clusters / annotation
## 3) Transfer cluster labels to each sample full singlets via FindTransferAnchors (one query at a time)
## 4) Donor x cluster pseudobulk from ALL labeled singlets
source("config/config.R")
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix)
  library(scDblFinder); library(SingleCellExperiment); library(harmony)
  library(edgeR); library(ggplot2)
})
set.seed(20261215)
DIR_SC <- file.path(ROOT, "05_results", "scrna")
DIR_FIG <- file.path(ROOT, "06_figures", "scrna")
DIR_TMP <- file.path(ROOT, "04_processed", "scrna_tmp_gse220243")
dir.create(DIR_SC, recursive=TRUE, showWarnings=FALSE)
dir.create(DIR_FIG, recursive=TRUE, showWarnings=FALSE)
dir.create(DIR_TMP, recursive=TRUE, showWarnings=FALSE)

MIN_FEATURES <- 200; MAX_FEATURES <- 6000; MAX_MT <- 20
MAX_CELLS_PER_DONOR_FOR_INTEGRATION <- 1500
MIN_CELLS_PER_DONOR_CLUSTER <- 10
MIN_DONORS_PER_GROUP <- 3

writeLines(c(
  "GSE220243 cell-type localization (label transfer to ALL singlets).",
  "Integration uses downsampled cells; donor x cluster PB uses all QC singlets after label transfer.",
  paste("MIN_FEATURES", MIN_FEATURES), paste("MAX_FEATURES", MAX_FEATURES), paste("MAX_MT", MAX_MT),
  paste("MAX_CELLS_PER_DONOR_FOR_INTEGRATION", MAX_CELLS_PER_DONOR_FOR_INTEGRATION),
  paste("MIN_CELLS_PER_DONOR_CLUSTER", MIN_CELLS_PER_DONOR_CLUSTER),
  paste("MIN_DONORS_PER_GROUP", MIN_DONORS_PER_GROUP),
  "SoupX not applied (filtered 10x only)."
), con=file.path(DIR_SC, "GSE220243_clusterLoc_v2_thresholds_20261215.txt"))

memlog <- function(tag) {
  m <- tryCatch(as.numeric(system("awk '/MemAvailable/ {print $2}' /proc/meminfo", intern=TRUE)), error=function(e) NA)
  log_msg(tag, " MemAvailable_kB=", m)
}

base <- file.path(ROOT, "02_raw_geo/scRNA/GSE220243/extracted/cartilage_10x")
samples <- sort(list.dirs(base, full.names=TRUE, recursive=FALSE))

qc_rows <- list(); integ_list <- list()
for (d in samples) {
  sid <- basename(d)
  parts <- strsplit(sid, "_", fixed=TRUE)[[1]]
  gsm <- parts[1]; samp <- parts[2]
  group <- if (grepl("OA", samp)) "OA" else "Control"
  counts <- Read10X(d)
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
  seu$gsm <- gsm; seu$donor <- samp; seu$group <- group; seu$sample_id <- sid
  mat <- GetAssayData(seu, layer="counts")
  saveRDS(list(counts=mat,
               meta=data.frame(cell=colnames(seu), donor=samp, group=group, gsm=gsm, sample_id=sid,
                               stringsAsFactors=FALSE)),
          file.path(DIR_TMP, paste0(sid, "_singlets.rds")))
  set.seed(20261215)
  if (ncol(seu) > MAX_CELLS_PER_DONOR_FOR_INTEGRATION) {
    seu_ds <- subset(seu, cells=sample(colnames(seu), MAX_CELLS_PER_DONOR_FOR_INTEGRATION))
  } else seu_ds <- seu
  seu_ds <- NormalizeData(seu_ds, verbose=FALSE)
  seu_ds <- FindVariableFeatures(seu_ds, nfeatures=2000, verbose=FALSE)
  integ_list[[sid]] <- seu_ds
  qc_rows[[sid]] <- data.table(sample_id=sid, gsm=gsm, donor=samp, group=group,
    n_before_qc=n0, n_after_qc=n1, n_doublets=n_dbl, n_singlets=n2, n_for_integration=ncol(seu_ds))
  log_msg(sid, " singlets=", n2, " integ=", ncol(seu_ds))
  memlog(paste0("after_", sid))
  rm(seu, sce, counts, mat, seu_ds); gc(verbose=FALSE)
}
qc <- rbindlist(qc_rows)
fwrite(qc, file.path(DIR_SC, "GSE220243_clusterLoc_v2_QC_20261215.csv"))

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
ggsave(file.path(DIR_FIG, "GSE220243_clusterLoc_v2_UMAP.pdf"),
  DimPlot(ref, reduction="umap", group.by=c("group","seurat_clusters","donor"), ncol=3), width=14, height=4)

Idents(ref) <- "seurat_clusters"
markers <- FindAllMarkers(ref, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, verbose=FALSE)
fwrite(as.data.table(markers), file.path(DIR_SC, "GSE220243_clusterLoc_v2_markers_20261215.csv"))
avg <- AverageExpression(ref, features=c("PECAM1","PTPRC","COL2A1","ACAN","SOX9","COMP","CLU","CHI3L1"),
                         group.by="seurat_clusters")$RNA
fwrite(as.data.table(as.matrix(avg), keep.rownames="gene"),
       file.path(DIR_SC, "GSE220243_clusterLoc_v2_keymarker_avgExpr_20261215.csv"))

deg <- fread(file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
all_labels <- list(); pb_cols <- list(); pb_meta <- list()
singlet_files <- list.files(DIR_TMP, pattern="_singlets.rds$", full.names=TRUE)
want <- paste0(basename(samples), "_singlets.rds")
singlet_files <- singlet_files[basename(singlet_files) %in% want]

for (f in singlet_files) {
  obj <- readRDS(f)
  sid <- unique(obj$meta$sample_id)
  donor <- unique(obj$meta$donor)
  group <- unique(obj$meta$group)
  query <- CreateSeuratObject(counts=obj$counts, project=sid)
  query$donor <- donor; query$group <- group; query$sample_id <- sid
  query <- NormalizeData(query, verbose=FALSE)
  anchors <- FindTransferAnchors(reference=ref, query=query, dims=1:20,
                                 reference.reduction="pca", verbose=FALSE)
  pred <- TransferData(anchorset=anchors, refdata=ref$seurat_clusters, dims=1:20, verbose=FALSE)
  query <- AddMetaData(query, metadata=pred)
  lab <- data.table(cell=colnames(query), sample_id=sid, donor=donor, group=group,
                    cluster=as.character(query$predicted.id),
                    prediction_score=as.numeric(query$prediction.score.max))
  all_labels[[sid]] <- lab
  mat <- GetAssayData(query, layer="counts")
  for (cl in unique(lab$cluster)) {
    idx <- which(lab$cluster == cl)
    if (length(idx) < MIN_CELLS_PER_DONOR_CLUSTER) next
    colname <- paste(donor, cl, sep="__")
    pb_cols[[colname]] <- Matrix::rowSums(mat[, idx, drop=FALSE])
    pb_meta[[colname]] <- data.table(col=colname, donor=donor, cluster=cl, group=group, n_cells=length(idx))
  }
  log_msg("transferred ", sid, " cells=", ncol(query), " clusters=", uniqueN(lab$cluster))
  memlog(paste0("after_transfer_", sid))
  rm(obj, query, anchors, pred, mat); gc(verbose=FALSE)
}

labels <- rbindlist(all_labels)
fwrite(labels, file.path(DIR_SC, "GSE220243_clusterLoc_v2_allSinglet_labels_20261215.csv"))
log_msg("ALL singlet labels n=", nrow(labels), " (should approximate sum of singlets)")

meta_pb <- rbindlist(pb_meta)
if (nrow(meta_pb) == 0) stop("no PB columns")
genes <- Reduce(union, lapply(pb_cols, names))
counts_pb <- do.call(cbind, lapply(meta_pb$col, function(cn) {
  v <- pb_cols[[cn]]; out <- numeric(length(genes)); names(out) <- genes
  out[names(v)] <- as.numeric(v); out
}))
colnames(counts_pb) <- meta_pb$col
storage.mode(counts_pb) <- "integer"
fwrite(meta_pb, file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorCluster_PB_meta_20261215.csv"))
saveRDS(list(counts=counts_pb, meta=meta_pb),
        file.path(DIR_PROC, "GSE220243_clusterLoc_v2_donorCluster_PB_20261215.rds"))

chk <- merge(qc[, .(sample_id, n_singlets)], labels[, .N, by=sample_id], by="sample_id", all=TRUE)
fwrite(chk, file.path(DIR_SC, "GSE220243_clusterLoc_v2_label_coverage_20261215.csv"))
print(chk)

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
  fwrite(loc, file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_byCluster_20261215.csv"))
  fwrite(loc[adj.P.Val_tissue < 0.05], file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_sig_20261215.csv"))
  log_msg("sig tissue-FDR=", sum(loc$adj.P.Val_tissue < 0.05, na.rm=TRUE), "/", nrow(loc))
}

saveRDS(ref, file.path(DIR_PROC, "GSE220243_clusterLoc_v2_ref_20261215.rds"))
memlog("final")
log_msg("11 FULL DONE")
