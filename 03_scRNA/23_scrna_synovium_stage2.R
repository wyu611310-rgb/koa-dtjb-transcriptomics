## 23_scrna_synovium_stage2.R
## Annotation of major synovial populations and descriptive distribution of the 55 synovial
## differential genes (16 up, 39 down; GSE55457 + GSE55235 discovery) across OA synovial populations.
## Donor is the unit for pseudobulk. No OA-vs-control testing (no controls). Seed 20261215.
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix); library(edgeR) })
source("config/config.R"); TAG <- "20261217"
DIR_RES <- file.path(ROOT, "05_results", "scrna_synovium_20261217")
DIR_PROC <- file.path(ROOT, "04_processed", "scrna_synovium_20261217")
LOG <- file.path(ROOT, "07_logs", paste0("scrna_synovium_stage2_", TAG, ".log"))
log_msg <- function(...) { m <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file=LOG, append=TRUE) }
set.seed(20261215)
MIN_CELLS_PB <- 10; MIN_DONORS_ELIGIBLE <- 3
EXCLUDE_FROM_RANK <- c("Proliferating cells")
log_msg("R ", R.version.string, "; Seurat ", packageVersion("Seurat"), "; edgeR ", packageVersion("edgeR"), "; limma ", packageVersion("limma"))
log_msg("MIN_CELLS_PB=", MIN_CELLS_PB, " MIN_DONORS_ELIGIBLE=", MIN_DONORS_ELIGIBLE, " excluded from top ranking: ", paste(EXCLUDE_FROM_RANK, collapse=";"))

genes_tab <- fread(file.path(ROOT, "05_results/synovium/synovium_DEGs_20261215.csv"))[, .(gene, direction)]
stopifnot(nrow(genes_tab) == 55, sum(genes_tab$direction=="up") == 16, sum(genes_tab$direction=="down") == 39)

ann <- list(
  GSE248453 = c("0"="Lining fibroblasts","4"="Lining fibroblasts","14"="Lining fibroblasts","2"="Sublining fibroblasts",
                "1"="Macrophages","3"="Macrophages","5"="Macrophages","9"="Dendritic cells","15"="Dendritic cells",
                "6"="T/NK cells","7"="B/plasma cells","10"="B/plasma cells","8"="Endothelial cells","11"="Mural cells",
                "13"="Mast cells","12"="Proliferating cells"),
  GSE152805 = c("0"="Lining fibroblasts","4"="Lining fibroblasts","1"="Sublining fibroblasts","2"="Sublining fibroblasts",
                "3"="Sublining fibroblasts","5"="Macrophages","6"="Dendritic cells","9"="T/NK cells","7"="Endothelial cells",
                "8"="Mural cells","10"="Mast cells","11"="Proliferating cells"))
ann_basis <- c("Lining fibroblasts"="PRG4, CD55, CLIC5, HTRA4, MMP3","Sublining fibroblasts"="THY1, CXCL12, COL1A1, SFRP2, MFAP5",
  "Macrophages"="CD68, C1QA, CD14, CD163, MARCO/TIMD4/LYVE1 or S100A8/LYZ","Dendritic cells"="CD1C, FCER1A, CLEC10A (pDC: LILRA4, CLEC4C)",
  "T/NK cells"="CD3E, CD2, NKG7, CD8A, PRF1","B/plasma cells"="MS4A1, CD79A, MZB1, JCHAIN, IGKC","Endothelial cells"="PECAM1, VWF, CDH5, KDR",
  "Mural cells"="ACTA2, RGS5, MYH11, NOTCH3","Mast cells"="TPSAB1, CPA3, KIT, MS4A2","Proliferating cells"="MKI67, DLGAP5, ASPM, UBE2C")
POP_ORDER <- names(ann_basis)

all_summary <- list()
for (DS in c("GSE248453","GSE152805")) {
  obj <- readRDS(file.path(DIR_PROC, paste0(DS, "_synovium_stage1_", TAG, ".rds")))
  cl <- as.character(obj$seurat_clusters); stopifnot(all(cl %in% names(ann[[DS]])))
  obj$population <- factor(unname(ann[[DS]][cl]), levels=POP_ORDER)
  pops <- intersect(POP_ORDER, unique(as.character(obj$population)))
  # annotation table
  at <- data.table(dataset=DS, cluster=names(ann[[DS]]), population=unname(ann[[DS]]))
  at[, n_cells := as.integer(table(cl)[cluster])]
  at[, basis_markers := ann_basis[population]]
  fwrite(at, file.path(DIR_RES, paste0(DS, "_synovium_cluster_annotation_", TAG, ".csv")))
  pc <- as.data.table(table(population=obj$population, donor=obj$donor))[N>0 | TRUE]
  pcw <- dcast(pc, population ~ donor, value.var="N"); pcw[, total := rowSums(.SD), .SDcols=setdiff(names(pcw),"population")]
  pcw[, n_donors_ge10 := rowSums(.SD >= MIN_CELLS_PB), .SDcols=setdiff(names(pcw),c("population","total"))]
  pcw <- pcw[total > 0]
  fwrite(pcw, file.path(DIR_RES, paste0(DS, "_synovium_population_cell_counts_", TAG, ".csv")))
  # UMAP coords for figures
  um <- Embeddings(obj, "umap"); fwrite(data.table(cell=rownames(um), UMAP1=um[,1], UMAP2=um[,2], donor=obj$donor, cluster=cl, population=as.character(obj$population)),
     file.path(DIR_PROC, paste0(DS, "_synovium_umap_coords_", TAG, ".csv")))
  # marker dot data
  mk <- c("PRG4","CD55","THY1","CXCL12","CD68","C1QA","CD14","CD1C","CD3E","NKG7","MS4A1","JCHAIN","PECAM1","VWF","ACTA2","RGS5","TPSAB1","CPA3","MKI67")
  mk <- intersect(mk, rownames(obj))
  dat <- GetAssayData(obj, layer="data"); cnt <- GetAssayData(obj, layer="counts")
  ALIAS <- c(CYR61="CCN1")  # current HGNC symbol of CYR61 is CCN1
  for (a in names(ALIAS)) if (!(a %in% rownames(dat)) && ALIAS[[a]] %in% rownames(dat)) {
    rownames(dat)[rownames(dat) == ALIAS[[a]]] <- a; rownames(cnt)[rownames(cnt) == ALIAS[[a]]] <- a
    log_msg(DS, " alias used: ", a, " measured as ", ALIAS[[a]]) }
  to_obj <- function(g) ifelse(g %in% rownames(obj), g, ifelse(g %in% names(ALIAS), ALIAS[g], g))
  dot <- rbindlist(lapply(pops, function(p) { idx <- which(obj$population == p)
    data.table(population=p, gene=mk, mean_expr=Matrix::rowMeans(dat[mk, idx, drop=FALSE]), det_frac=Matrix::rowMeans(cnt[mk, idx, drop=FALSE] > 0)) }))
  fwrite(dot, file.path(DIR_RES, paste0(DS, "_synovium_population_marker_dot_", TAG, ".csv")))

  g_present <- intersect(genes_tab$gene, rownames(dat))
  missing <- setdiff(genes_tab$gene, rownames(dat))
  log_msg(DS, " genes present=", length(g_present), " missing=", paste(missing, collapse=";"))
  # cell-level stats
  cell_stats <- rbindlist(lapply(pops, function(p) { idx <- which(obj$population == p)
    data.table(gene=g_present, population=p, n_cells=length(idx), det_frac=Matrix::rowMeans(cnt[g_present, idx, drop=FALSE] > 0),
               mean_lognorm=Matrix::rowMeans(dat[g_present, idx, drop=FALSE])) }))
  # donor x population pseudobulk
  key <- paste(obj$donor, obj$population, sep="__")
  tabk <- table(key); keep_k <- names(tabk)[tabk >= MIN_CELLS_PB]
  pb <- sapply(keep_k, function(k) Matrix::rowSums(cnt[, key == k, drop=FALSE]))
  pbm <- data.table(col=keep_k, donor=sub("__.*","",keep_k), population=sub(".*__","",keep_k), n_cells=as.integer(tabk[keep_k]))
  y <- DGEList(pb)
  kp <- filterByExpr(y, group=pbm$population)
  nf <- calcNormFactors(y[kp, , keep.lib.sizes=FALSE], method="TMM")$samples$norm.factors
  y$samples$norm.factors <- nf
  lcpm <- cpm(y, log=TRUE, prior.count=2)
  pbm[, lib_size := y$samples$lib.size][, tmm_factor := nf]
  fwrite(pbm, file.path(DIR_RES, paste0(DS, "_synovium_donorPopulation_PB_meta_", TAG, ".csv")))
  pb_long <- rbindlist(lapply(seq_len(nrow(pbm)), function(j) data.table(gene=g_present, donor=pbm$donor[j], population=pbm$population[j],
                     n_cells=pbm$n_cells[j], logCPM_TMM=lcpm[g_present, pbm$col[j]])))
  fwrite(merge(pb_long, genes_tab, by="gene"), file.path(DIR_RES, paste0(DS, "_synovium_DEG55_donorPB_logCPM_long_", TAG, ".csv")))
  elig <- pbm[, .(n_donors=.N), by=population][n_donors >= MIN_DONORS_ELIGIBLE & !(population %in% EXCLUDE_FROM_RANK), population]
  pb_sum <- pb_long[, .(n_donors_PB=.N, donor_mean_logCPM=mean(logCPM_TMM), donor_sd_logCPM=sd(logCPM_TMM)), by=.(gene, population)]
  gp <- merge(cell_stats, pb_sum, by=c("gene","population"), all.x=TRUE)
  gp[, eligible_for_ranking := population %in% elig]
  gp <- merge(gp, genes_tab, by="gene"); gp[, dataset := DS]
  setcolorder(gp, c("dataset","gene","direction","population"))
  gp[, population := factor(population, levels=POP_ORDER)]; setorder(gp, direction, gene, population); gp[, population := as.character(population)]
  fwrite(gp, file.path(DIR_RES, paste0(DS, "_synovium_DEG55_perGene_perPopulation_stats_", TAG, ".csv")))
  # concentration and donor consistency
  donors <- sort(unique(pbm$donor))
  cons <- rbindlist(lapply(g_present, function(g) {
    e <- gp[gene == g & eligible_for_ranking == TRUE]
    o <- e[order(-donor_mean_logCPM)]
    top <- o$population[1]
    od <- e[order(-det_frac)]; oe <- e[order(-mean_lognorm)]
    dl <- pb_long[gene == g & population %in% elig]
    dtop <- dl[, .SD[which.max(logCPM_TMM)], by=donor]
    ndon_eval <- nrow(dtop[population == top | TRUE])
    ndon_have_top <- dl[population == top, uniqueN(donor)]
    mode_pop <- dtop[, .N, by=population][order(-N)]
    data.table(gene=g, top_population_PB=top, top_donor_mean_logCPM=o$donor_mean_logCPM[1], second_population_PB=o$population[2],
      second_donor_mean_logCPM=o$donor_mean_logCPM[2], margin_top_vs_second_logCPM=o$donor_mean_logCPM[1]-o$donor_mean_logCPM[2],
      top_population_detFrac=od$population[1], top_detFrac=od$det_frac[1], top_population_meanExpr=oe$population[1], top_meanExpr=oe$mean_lognorm[1],
      top_detFrac_in_PBtop=e[population==top, det_frac], n_donors_evaluated=ndon_eval, n_donors_with_top_population=ndon_have_top,
      n_donors_top_rank_same=sum(dtop$population == top),
      donor_top_populations=paste(paste0(dtop$donor, ":", dtop$population), collapse="; "),
      max_detFrac_any_population=max(e$det_frac))
  }))
  cons <- merge(cons, genes_tab, by="gene"); cons[, dataset := DS]
  cons[, low_detection_flag := max_detFrac_any_population < 0.05]
  setcolorder(cons, c("dataset","gene","direction")); setorder(cons, direction, top_population_PB, -n_donors_top_rank_same)
  fwrite(cons, file.path(DIR_RES, paste0(DS, "_synovium_DEG55_donor_consistency_", TAG, ".csv")))
  # module scores
  up <- intersect(genes_tab[direction=="up", gene], g_present); dn <- intersect(genes_tab[direction=="down", gene], g_present)
  set.seed(20261215)
  obj <- AddModuleScore(obj, features=list(unname(to_obj(up)), unname(to_obj(dn))), name="DEGset", seed=20261215, ctrl=100)
  ms <- data.table(donor=obj$donor, population=as.character(obj$population), up=obj$DEGset1, down=obj$DEGset2)
  msd <- ms[, .(n_cells=.N, up_module=mean(up), down_module=mean(down)), by=.(donor, population)][n_cells >= MIN_CELLS_PB]
  fwrite(msd, file.path(DIR_RES, paste0(DS, "_synovium_DEGset_moduleScore_donorPopulation_", TAG, ".csv")))
  msp <- msd[, .(n_donors=.N, median_up_module=median(up_module), median_down_module=median(down_module)), by=population]
  mtop_up <- msd[population %in% elig, .SD[which.max(up_module)], by=donor][, .N, by=population][order(-N)]
  mtop_dn <- msd[population %in% elig, .SD[which.max(down_module)], by=donor][, .N, by=population][order(-N)]
  msp[, n_donors_top_up_module := mtop_up$N[match(population, mtop_up$population)]]
  msp[, n_donors_top_down_module := mtop_dn$N[match(population, mtop_dn$population)]]
  fwrite(msp, file.path(DIR_RES, paste0(DS, "_synovium_DEGset_moduleScore_populationSummary_", TAG, ".csv")))
  s <- cons[, .N, by=.(direction, top_population_PB)][order(direction, -N)]
  s[, dataset := DS]; all_summary[[DS]] <- s
  log_msg(DS, " cells=", ncol(obj), " donors=", length(donors), " eligible populations: ", paste(elig, collapse=";"))
  rm(obj, dat, cnt); gc(verbose=FALSE)
}
fwrite(rbindlist(all_summary), file.path(DIR_RES, paste0("synovium_DEG55_topPopulation_counts_bothDatasets_", TAG, ".csv")))
# cross-dataset agreement of top population
c1 <- fread(file.path(DIR_RES, paste0("GSE248453_synovium_DEG55_donor_consistency_", TAG, ".csv")))
c2 <- fread(file.path(DIR_RES, paste0("GSE152805_synovium_DEG55_donor_consistency_", TAG, ".csv")))
cc <- merge(c1[, .(gene, direction, top_GSE248453=top_population_PB, donors_same_GSE248453=n_donors_top_rank_same, donors_eval_GSE248453=n_donors_evaluated)],
            c2[, .(gene, top_GSE152805=top_population_PB, donors_same_GSE152805=n_donors_top_rank_same, donors_eval_GSE152805=n_donors_evaluated)], by="gene", all=TRUE)
cc[, same_top_population := top_GSE248453 == top_GSE152805]
fwrite(cc, file.path(DIR_RES, paste0("synovium_DEG55_topPopulation_crossDataset_", TAG, ".csv")))
log_msg("stage2 done; cross-dataset same top population: ", sum(cc$same_top_population, na.rm=TRUE), "/", sum(!is.na(cc$same_top_population)))
