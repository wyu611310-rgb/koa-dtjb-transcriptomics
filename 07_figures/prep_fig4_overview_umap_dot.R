
suppressPackageStartupMessages({library(Seurat); library(data.table)})
source("config/config.R")
R <- ROOT; OUT <- file.path(R,"06_figures/chapter3_results/intermediate")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
for (ds in c("GSE220243","GSE255460")) {
  f <- if (ds=="GSE220243") "GSE220243_clusterLoc_v2_ref_20261215.rds" else "GSE255460_clusterLoc_ref_20261215.rds"
  ref <- readRDS(file.path(R,"04_processed",f))
  cat(ds, "ref cells", ncol(ref), " reductions:", paste(Reductions(ref),collapse=","), "\n")
  print(table(ref$seurat_clusters))
  um <- Embeddings(ref,"umap")
  d <- data.table(cell=rownames(um), UMAP1=um[,1], UMAP2=um[,2], cluster=as.character(ref$seurat_clusters), group=ref$group, donor=ref$donor)
  fwrite(d, file.path(OUT, paste0(ds,"_ref_umap_coords.csv")))
  ann <- fread(file.path(R,"05_results/scrna", if (ds=="GSE220243") "GSE220243_cluster_celltype_annotation_20261215.csv" else "GSE255460_cluster_celltype_annotation_20261215.csv"))
  print(ann[,.(cluster,celltype_en,key_markers)])
  g <- unique(trimws(unlist(strsplit(gsub("\\(.*?\\)","",ann$key_markers), "[;,]"))))
  g <- unique(c(g, "COL2A1","ACAN","SOX9","PECAM1","PTPRC"))
  g <- g[g %in% rownames(ref)]
  Idents(ref) <- "seurat_clusters"
  dp <- DotPlot(ref, features=g)$data
  fwrite(as.data.table(dp, keep.rownames=FALSE), file.path(OUT, paste0(ds,"_ref_dotplot_keymarkers.csv")))
  rm(ref); gc()
}
for (f in c("GSE220243_clusterLoc_v2_donorCluster_PB_20261215.rds","GSE255460_clusterLoc_donorCluster_PB_20261215.rds")) { x <- readRDS(file.path(R,"04_processed",f)); cat(f, names(x), dim(x$counts), "\n"); print(head(x$meta,2)) }

