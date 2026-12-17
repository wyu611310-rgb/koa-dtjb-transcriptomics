source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))

FDR_CUT <- 0.05
LFC_CUT <- 1

# ---------- Define cartilage DEGs from GSE114007 main ONLY ----------
cart_main <- fread(file.path(DIR_RES_C, "GSE114007_main_platform_group_DEG_full.csv"))
cart_deg <- cart_main[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]
cart_deg[, direction := fifelse(logFC > 0, "up", "down")]
cart_deg[, defined_from := "GSE114007_main_platform_group"]
cart_deg[, defined_time := as.character(Sys.time())]
setorder(cart_deg, adj.P.Val)
fwrite(cart_deg, file.path(DIR_RES_C, "cartilage_DEGs_edgeR_20261215.csv"))
log_msg("cartilage DEGs n=", nrow(cart_deg))

# Sensitivity comparison for DEGs
sensA <- fread(file.path(DIR_RES_C, "GSE114007_sensA_platform_age_sex_group_DEG_full.csv"))
sensB_files <- list.files(DIR_RES_C, pattern = "GSE114007_sensB_.*_DEG_full.csv", full.names = TRUE)
sensB <- if (length(sensB_files)) fread(sensB_files[1]) else NULL

cmp <- cart_deg[, .(gene, logFC_main = logFC, SE_main = SE, CI.L_main = CI.L, CI.R_main = CI.R,
                     FDR_main = adj.P.Val, dir_main = direction)]
cmp <- merge(cmp, sensA[, .(gene, logFC_sensA = logFC, SE_sensA = SE, CI.L_sensA = CI.L, CI.R_sensA = CI.R,
                            FDR_sensA = adj.P.Val)], by = "gene", all.x = TRUE)
cmp[, dir_sensA := fifelse(is.na(logFC_sensA), NA_character_, fifelse(logFC_sensA > 0, "up", "down"))]
cmp[, same_dir_sensA := dir_main == dir_sensA]
if (!is.null(sensB)) {
  cmp <- merge(cmp, sensB[, .(gene, logFC_sensB = logFC, SE_sensB = SE, CI.L_sensB = CI.L, CI.R_sensB = CI.R,
                              FDR_sensB = adj.P.Val)], by = "gene", all.x = TRUE)
  cmp[, dir_sensB := fifelse(is.na(logFC_sensB), NA_character_, fifelse(logFC_sensB > 0, "up", "down"))]
  cmp[, same_dir_sensB := dir_main == dir_sensB]
}
fwrite(cmp, file.path(DIR_RES_C, "GSE114007_sensitivity_comparison_DEGs_20261215.csv"))
log_msg("sensA same direction ", sum(cmp$same_dir_sensA, na.rm=TRUE), "/", sum(!is.na(cmp$same_dir_sensA)))
if ("same_dir_sensB" %in% names(cmp))
  log_msg("sensB same direction ", sum(cmp$same_dir_sensB, na.rm=TRUE), "/", sum(!is.na(cmp$same_dir_sensB)))

# Cartilage replication in GSE117999 (after DEG definition)
rep117 <- fread(file.path(DIR_RES_C, "GSE117999_main_author10plus10_DEG_full.csv"))
rep117_all <- fread(file.path(DIR_RES_C, "GSE117999_all24_DEG_full.csv"))
cart_rep <- merge(
  cart_deg[, .(gene, logFC_disc = logFC, CI.L_disc = CI.L, CI.R_disc = CI.R, dir_disc = direction, FDR_disc = adj.P.Val)],
  rep117[, .(gene, logFC_rep = logFC, CI.L_rep = CI.L, CI.R_rep = CI.R, FDR_rep = adj.P.Val, SE_rep = SE)],
  by = "gene", all.x = TRUE
)
cart_rep[, dir_rep := fifelse(is.na(logFC_rep), NA_character_, fifelse(logFC_rep > 0, "up", "down"))]
cart_rep[, direction_replicated := dir_disc == dir_rep]
cart_rep <- merge(cart_rep,
  rep117_all[, .(gene, logFC_rep_all24 = logFC, CI.L_rep_all24 = CI.L, CI.R_rep_all24 = CI.R, FDR_rep_all24 = adj.P.Val)],
  by = "gene", all.x = TRUE)
fwrite(cart_rep, file.path(DIR_RES_C, "cartilage_replication_GSE117999_20261215.csv"))
log_msg("cartilage direction replicated ", sum(cart_rep$direction_replicated, na.rm=TRUE),
        "/", sum(!is.na(cart_rep$direction_replicated)),
        " (missing in rep ", sum(is.na(cart_rep$logFC_rep)), ")")

# ---------- Synovium DEGs: BOTH discovery cohorts ----------
s554 <- fread(file.path(DIR_RES_S, "GSE55457_main_DEG_full.csv"))
s552 <- fread(file.path(DIR_RES_S, "GSE55235_main_DEG_full.csv"))
c554 <- s554[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT, .(gene, logFC_554 = logFC, FDR_554 = adj.P.Val,
              CI.L_554 = CI.L, CI.R_554 = CI.R, SE_554 = SE, dir_554 = fifelse(logFC>0,"up","down"))]
c552 <- s552[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT, .(gene, logFC_552 = logFC, FDR_552 = adj.P.Val,
              CI.L_552 = CI.L, CI.R_552 = CI.R, SE_552 = SE, dir_552 = fifelse(logFC>0,"up","down"))]
syn_deg <- merge(c554, c552, by = "gene")
syn_deg <- syn_deg[dir_554 == dir_552]
syn_deg[, direction := dir_554]
syn_deg[, defined_from := "GSE55457_AND_GSE55235"]
syn_deg[, defined_time := as.character(Sys.time())]
setorder(syn_deg, FDR_554, FDR_552)
fwrite(syn_deg, file.path(DIR_RES_S, "synovium_DEGs_20261215.csv"))
log_msg("synovial DEGs n=", nrow(syn_deg))

# Replication after DEG definition
s206 <- fread(file.path(DIR_RES_S, "GSE206848_main_DEG_full.csv"))
s821 <- fread(file.path(DIR_RES_S, "GSE82107_main_DEG_full.csv"))
syn_rep <- syn_deg[, .(gene, direction, logFC_554, logFC_552)]
syn_rep <- merge(syn_rep, s206[, .(gene, logFC_206 = logFC, CI.L_206 = CI.L, CI.R_206 = CI.R, FDR_206 = adj.P.Val, SE_206 = SE)], by="gene", all.x=TRUE)
syn_rep <- merge(syn_rep, s821[, .(gene, logFC_821 = logFC, CI.L_821 = CI.L, CI.R_821 = CI.R, FDR_821 = adj.P.Val, SE_821 = SE)], by="gene", all.x=TRUE)
syn_rep[, dir_206 := fifelse(is.na(logFC_206), NA_character_, fifelse(logFC_206>0,"up","down"))]
syn_rep[, dir_821 := fifelse(is.na(logFC_821), NA_character_, fifelse(logFC_821>0,"up","down"))]
syn_rep[, dir_rep_206 := direction == dir_206]
syn_rep[, dir_rep_821 := direction == dir_821]
fwrite(syn_rep, file.path(DIR_RES_S, "synovium_replication_GSE206848_GSE82107_20261215.csv"))
log_msg("synovium dir rep 206: ", sum(syn_rep$dir_rep_206, na.rm=TRUE), "/", sum(!is.na(syn_rep$dir_rep_206)))
log_msg("synovium dir rep 821: ", sum(syn_rep$dir_rep_821, na.rm=TRUE), "/", sum(!is.na(syn_rep$dir_rep_821)))

# ---------- Synovium REML metafor (genes in >=3/4 cohorts) ----------
# Build long table of effects for all genes present in any cohort
all_genes <- unique(c(s554$gene, s552$gene, s206$gene, s821$gene))
# For efficiency, meta only DEGs + optionally all genes intersecting 3 cohorts
# Plan: merge SE/logFC for genes detected in >=3 cohorts
mk <- function(dt, tag) dt[, .(gene, yi = logFC, sei = SE, cohort = tag)]
long <- rbindlist(list(
  mk(s554, "GSE55457"), mk(s552, "GSE55235"), mk(s206, "GSE206848"), mk(s821, "GSE82107")
), use.names = TRUE)
long <- long[is.finite(yi) & is.finite(sei) & sei > 0]
counts_g <- long[, .N, by = gene]
genes_meta <- counts_g[N >= 3, gene]
log_msg("synovium genes eligible for meta (>=3 cohorts): ", length(genes_meta))

meta_res <- rbindlist(lapply(genes_meta, function(g) {
  d <- long[gene == g]
  fit <- tryCatch(rma(yi = yi, sei = sei, data = d, method = "REML"), error = function(e) e)
  if (inherits(fit, "error")) {
    return(data.table(gene = g, k = nrow(d), beta = NA_real_, se = NA_real_,
                      CI.L = NA_real_, CI.R = NA_real_, pval = NA_real_,
                      Q = NA_real_, Qp = NA_real_, I2 = NA_real_, tau2 = NA_real_,
                      note = conditionMessage(fit)))
  }
  data.table(gene = g, k = fit$k, beta = as.numeric(fit$b), se = fit$se,
             CI.L = fit$ci.lb, CI.R = fit$ci.ub, pval = fit$pval,
             Q = fit$QE, Qp = fit$QEp, I2 = fit$I2, tau2 = fit$tau2, note = NA_character_)
}), fill = TRUE)
meta_res[, adj.P.Val := p.adjust(pval, method = "BH")]
setorder(meta_res, pval)
fwrite(meta_res, file.path(DIR_RES_S, "synovium_metafor_REML_ge3cohorts_20261215.csv"))
# also subset to DEGs
meta_deg <- meta_res[gene %in% syn_deg$gene]
fwrite(meta_deg, file.path(DIR_RES_S, "synovium_metafor_REML_DEGs_20261215.csv"))
log_msg("metafor done; DEGs with meta n=", nrow(meta_deg))

# Summary counts
deg_counts <- data.table(
  cohort = c("GSE114007_main","GSE117999_main","GSE117999_all24",
             "GSE55457","GSE55235","GSE206848","GSE82107"),
  n_DEG_FDRlt0.05_absLFCge1 = c(
    nrow(cart_main[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]),
    nrow(rep117[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]),
    nrow(rep117_all[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]),
    nrow(c554), nrow(c552),
    nrow(s206[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]),
    nrow(s821[adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT])
  )
)
fwrite(deg_counts, file.path(DIR_RES_Q, "DEG_count_summary_20261215.csv"))
log_msg("summary written")
