## GSVA Hallmark + decoupleR PROGENy/CollecTRI ulm on donor×cluster pseudobulk 
## Only clusters meeting MIN_DONORS_PER_GROUP=3 in both groups get OA vs Control limma tests.
## Descriptive clusters: scores may be written without p-values.
source("config/config.R")
suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(limma); library(GSVA)
  library(msigdbr); library(decoupleR)
})
DIR_SC <- file.path(ROOT, "05_results", "scrna")
DIR_PATH <- file.path(ROOT, "05_results", "pathway")
MIN_DONORS <- 3L
set.seed(SEED)

h <- msigdbr(species = "Homo sapiens", collection = "H")
gsets <- split(h$gene_symbol, h$gs_name)
log_msg("Hallmark sets=", length(gsets))

prog_net <- fread(file.path(DIR_PATH, "PROGENy_network_human_top100_20261215.csv"))
col_net <- fread(file.path(DIR_PATH, "CollecTRI_network_human_for_decoupleR_20261215.csv"))
# expect source,target,mor
if (!all(c("source", "target", "mor") %in% names(col_net))) {
  # try rescued
  col_net <- fread(file.path(DIR_PATH, "CollecTRI_network_human_rescued_omnipath_20261215.csv"))
}
log_msg("PROGENy edges=", nrow(prog_net), " CollecTRI edges=", nrow(col_net))

run_one_dataset <- function(pb_rds, meta_csv, prefix) {
  pb_obj <- readRDS(pb_rds)
  pb <- if (is.list(pb_obj) && !is.null(pb_obj$counts)) pb_obj$counts else pb_obj
  meta <- if (is.list(pb_obj) && !is.null(pb_obj$meta)) as.data.table(pb_obj$meta) else fread(meta_csv)
  meta[, cluster := as.character(cluster)]
  stopifnot(setequal(colnames(pb), meta$col))
  pb <- pb[, meta$col, drop = FALSE]
  # TMM logCPM on full PB matrix
  dge <- DGEList(counts = as.matrix(pb))
  dge <- calcNormFactors(dge)
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)
  log_msg(prefix, " PB genes=", nrow(logcpm), " samples=", ncol(logcpm))

  # GSVA
  param <- gsvaParam(logcpm, gsets, minSize = 5, maxSize = 500)
  gsva_mat <- gsva(param, verbose = FALSE)
  gsva_long <- melt(as.data.table(gsva_mat, keep.rownames = "pathway"),
                    id.vars = "pathway", variable.name = "col", value.name = "score")
  gsva_long[, col := as.character(col)]
  gsva_long <- merge(gsva_long, meta, by = "col", all.x = TRUE)
  fwrite(gsva_long, file.path(DIR_SC, paste0(prefix, "_PB_GSVA_Hallmark_scores_long_20261215.csv")))

  # decoupleR ulm helpers
  run_ulm_net <- function(net, label) {
    act <- run_ulm(mat = logcpm, network = as.data.frame(net),
                   .source = "source", .target = "target", .mor = "mor", minsize = 5)
    act <- as.data.table(act)
    # condition, source, score, ...
    setnames(act, "condition", "col", skip_absent = TRUE)
    if (!"col" %in% names(act) && "condition" %in% names(act)) act[, col := condition]
    act[, col := as.character(col)]
    act <- merge(act, meta, by = "col", all.x = TRUE)
    act[, activity_type := label]
    act
  }
  prog_act <- run_ulm_net(prog_net, "PROGENy_ulm")
  col_act <- run_ulm_net(col_net, "CollecTRI_ulm")
  fwrite(prog_act, file.path(DIR_SC, paste0(prefix, "_PB_PROGENy_ulm_scores_long_20261215.csv")))
  fwrite(col_act, file.path(DIR_SC, paste0(prefix, "_PB_CollecTRI_ulm_scores_long_20261215.csv")))

  # limma OA vs Control per eligible cluster
  limma_by_cluster <- function(score_long, feature_col, score_col = "score", out_prefix) {
    rows <- list()
    for (cl in unique(meta$cluster)) {
      mcl <- meta[cluster == cl]
      n_oa <- uniqueN(mcl[group == "OA", donor])
      n_ct <- uniqueN(mcl[group == "Control", donor])
      if (n_oa < MIN_DONORS || n_ct < MIN_DONORS) {
        log_msg(prefix, " ", out_prefix, " cluster ", cl, " descriptive-only OA=", n_oa, " Ctrl=", n_ct)
        next
      }
      sub <- score_long[col %in% mcl$col]
      wide <- dcast(sub, as.formula(paste(feature_col, "~ col")), value.var = score_col)
      mat <- as.matrix(wide[, -1, with = FALSE])
      rownames(mat) <- wide[[feature_col]]
      ph <- as.data.frame(mcl[match(colnames(mat), mcl$col)])
      ph$group <- factor(ph$group, levels = c("Control", "OA"))
      design <- model.matrix(~ group, data = ph)
      fit <- eBayes(lmFit(mat, design))
      tt <- topTable(fit, coef = "groupOA", n = Inf, sort.by = "none")
      tt <- as.data.table(tt, keep.rownames = feature_col)
      tt[, `:=`(cluster = cl, n_OA_donors = n_oa, n_Control_donors = n_ct, dataset = prefix)]
      rows[[cl]] <- tt
    }
    if (!length(rows)) return(NULL)
    out <- rbindlist(rows, fill = TRUE)
    out[, adj.P.Val_tissue := p.adjust(P.Value, method = "BH")]
    fwrite(out, file.path(DIR_SC, paste0(prefix, "_PB_", out_prefix, "_limma_byCluster_20261215.csv")))
    fwrite(out[adj.P.Val_tissue < 0.05], file.path(DIR_SC, paste0(prefix, "_PB_", out_prefix, "_limma_sig_20261215.csv")))
    log_msg(prefix, " ", out_prefix, " tests=", nrow(out), " tissueFDR<0.05=", sum(out$adj.P.Val_tissue < 0.05, na.rm = TRUE))
    out
  }

  limma_by_cluster(gsva_long, "pathway", "score", "GSVA_Hallmark")
  limma_by_cluster(prog_act, "source", "score", "PROGENy_ulm")
  limma_by_cluster(col_act, "source", "score", "CollecTRI_ulm")
  invisible(TRUE)
}

# Check prior existence
prior <- list.files(DIR_SC, pattern = "PB_GSVA_Hallmark")
if (length(prior)) log_msg("NOTE existing PB GSVA files: ", paste(prior, collapse = ", "))

ok220 <- tryCatch({
  run_one_dataset(
    file.path(DIR_PROC, "GSE220243_clusterLoc_v2_donorCluster_PB_20261215.rds"),
    file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorCluster_PB_meta_20261215.csv"),
    "GSE220243"
  )
}, error = function(e) { log_msg("GSE220243 PB activity FAILED: ", conditionMessage(e)); FALSE })

gc(verbose = FALSE)
ok255 <- tryCatch({
  run_one_dataset(
    file.path(DIR_PROC, "GSE255460_clusterLoc_donorCluster_PB_20261215.rds"),
    file.path(DIR_SC, "GSE255460_clusterLoc_donorCluster_PB_meta_20261215.csv"),
    "GSE255460"
  )
}, error = function(e) { log_msg("GSE255460 PB activity FAILED: ", conditionMessage(e)); FALSE })

writeLines(c(
  "scRNA donor×cluster PB activity scoring",
  "Method: TMM logCPM -> GSVA Hallmark; decoupleR run_ulm PROGENy + CollecTRI",
  "Statistical unit: donor×cluster pseudobulk columns",
  "OA vs Control limma only if both groups have >=3 donors (MIN_DONORS_PER_GROUP=3)",
  "Multiple-testing: BH within each tissue/dataset across cluster×feature tests (adj.P.Val_tissue)",
  paste("GSE220243_ok", ok220),
  paste("GSE255460_ok", ok255)
), con = file.path(DIR_SC, "PB_GSVA_decoupleR_README_20261215.txt"))

log_msg("PB GSVA/decoupleR DONE")
