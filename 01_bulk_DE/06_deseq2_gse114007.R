## DESeq2 differential expression for GSE114007
source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})
log_msg("DESeq2 version ", as.character(packageVersion("DESeq2")))
log_msg("BiocParallel version ", as.character(packageVersion("BiocParallel")))

obj <- readRDS(file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))
counts <- obj$counts
ph <- as.data.frame(obj$pheno)
ph$group <- factor(ph$group, levels = c("Control", "OA"))
ph$platform <- factor(ph$platform)
ph$sex <- factor(ph$sex)
stopifnot(identical(colnames(counts), ph$sample))

lowexpr_filter <- function(counts, ph) {
  n_oa <- sum(ph$group == "OA")
  n_ct <- sum(ph$group == "Control")
  min_n <- min(n_oa, n_ct)
  keep <- rowSums(counts >= 10) >= min_n
  list(counts = counts[keep, , drop = FALSE], min_n = min_n, n_keep = sum(keep), n_total = nrow(counts))
}

run_deseq2 <- function(counts, ph, design, prefix) {
  lf <- lowexpr_filter(counts, ph)
  log_msg(prefix, " lowexpr keep ", lf$n_keep, "/", lf$n_total, " (counts>=10 in >=", lf$min_n, ")")
  cts <- lf$counts
  ph2 <- ph
  rownames(ph2) <- ph2$sample
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = ph2, design = design)
  dds <- DESeq(dds, quiet = TRUE)
  coef <- resultsNames(dds)
  log_msg(prefix, " resultsNames: ", paste(coef, collapse = ", "))
  res_wald <- results(dds, name = "group_OA_vs_Control")
  # apeglm shrink for effect size reporting (optional)
  res_ape <- tryCatch(
    lfcShrink(dds, coef = "group_OA_vs_Control", type = "apeglm", quiet = TRUE),
    error = function(e) {
      log_msg(prefix, " apeglm failed: ", conditionMessage(e), "; continue Wald only")
      NULL
    }
  )
  dt <- data.table(
    gene = rownames(res_wald),
    logFC = as.numeric(res_wald$log2FoldChange),
    SE = as.numeric(res_wald$lfcSE),
    CI.L = as.numeric(res_wald$log2FoldChange - 1.96 * res_wald$lfcSE),
    CI.R = as.numeric(res_wald$log2FoldChange + 1.96 * res_wald$lfcSE),
    baseMean = as.numeric(res_wald$baseMean),
    P.Value = as.numeric(res_wald$pvalue),
    adj.P.Val = as.numeric(res_wald$padj)
  )
  if (!is.null(res_ape)) {
    dt[, logFC_apeglm := as.numeric(res_ape$log2FoldChange[match(gene, rownames(res_ape))])]
  }
  setorder(dt, adj.P.Val, na.last = TRUE)
  out <- file.path(DIR_RES_C, paste0(prefix, "_DEG_full.csv"))
  fwrite(dt, out)
  log_msg("wrote ", out, " nrow=", nrow(dt),
          " DEG=", sum(!is.na(dt$adj.P.Val) & dt$adj.P.Val < 0.05 & abs(dt$logFC) >= 1))
  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)
  pheno <- data.frame(sample = colnames(mat), group = as.character(ph2[colnames(mat), "group"]),
                      platform = as.character(ph2[colnames(mat), "platform"]))
  qc_plots(mat, pheno, prefix)
  invisible(dt)
}

deg_main <- run_deseq2(counts, ph, ~ platform + group, "GSE114007_DESeq2_main_platform_group")
deg_A <- run_deseq2(counts, ph, ~ platform + age + sex + group, "GSE114007_DESeq2_sensA_platform_age_sex_group")

ov_lo <- max(min(ph$age[ph$group == "Control"], na.rm = TRUE), min(ph$age[ph$group == "OA"], na.rm = TRUE))
ov_hi <- min(max(ph$age[ph$group == "Control"], na.rm = TRUE), max(ph$age[ph$group == "OA"], na.rm = TRUE))
ph_ov <- ph[ph$age >= ov_lo & ph$age <= ov_hi, ]
counts_ov <- counts[, ph_ov$sample, drop = FALSE]
log_msg("DESeq2 sensB age overlap [", ov_lo, ",", ov_hi, "] nCtrl=", sum(ph_ov$group=="Control"),
        " nOA=", sum(ph_ov$group=="OA"))
fwrite(as.data.table(ph_ov), file.path(DIR_META, "GSE114007_DESeq2_age_overlap_samples.csv"))
deg_B <- tryCatch(
  run_deseq2(counts_ov, ph_ov, ~ platform + group, "GSE114007_DESeq2_sensB_ageOverlap_platform_group"),
  error = function(e) {
    log_msg("DESeq2 sensB platform model failed: ", conditionMessage(e))
    run_deseq2(counts_ov, ph_ov, ~ group, "GSE114007_DESeq2_sensB_ageOverlap_group_only")
  }
)

FDR_CUT <- 0.05; LFC_CUT <- 1
deg <- deg_main[!is.na(adj.P.Val) & adj.P.Val < FDR_CUT & abs(logFC) >= LFC_CUT]
deg[, direction := fifelse(logFC > 0, "up", "down")]
deg[, defined_from := "GSE114007_DESeq2_main_platform_group"]
deg[, defined_time := as.character(Sys.time())]
setorder(deg, adj.P.Val)
fwrite(deg, file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
log_msg("DESeq2 cartilage DEGs n=", nrow(deg), " up=", sum(deg$direction=="up"),
        " down=", sum(deg$direction=="down"))

edge <- fread(file.path(DIR_RES_C, "cartilage_DEGs_edgeR_20261215.csv"))
cmp_methods <- data.table(
  n_edgeR = nrow(edge),
  n_DESeq2 = nrow(deg),
  n_intersect = length(intersect(edge$gene, deg$gene)),
  n_edgeR_only = length(setdiff(edge$gene, deg$gene)),
  n_DESeq2_only = length(setdiff(deg$gene, edge$gene))
)
both <- merge(
  edge[, .(gene, dir_edgeR = direction, logFC_edgeR = logFC, FDR_edgeR = adj.P.Val)],
  deg[, .(gene, dir_DESeq2 = direction, logFC_DESeq2 = logFC, FDR_DESeq2 = adj.P.Val)],
  by = "gene"
)
both[, same_dir := dir_edgeR == dir_DESeq2]
cmp_methods[, n_intersect_same_dir := sum(both$same_dir)]
fwrite(cmp_methods, file.path(DIR_RES_C, "cartilage_edgeR_vs_DESeq2_DEG_overlap_20261215.csv"))
fwrite(both, file.path(DIR_RES_C, "cartilage_edgeR_vs_DESeq2_intersect_genes_20261215.csv"))
log_msg("edgeR vs DESeq2: n_edgeR=", cmp_methods$n_edgeR, " n_DESeq2=", cmp_methods$n_DESeq2,
        " intersect=", cmp_methods$n_intersect, " same_dir=", cmp_methods$n_intersect_same_dir)

sens_cmp <- deg[, .(gene, logFC_main = logFC, SE_main = SE, CI.L_main = CI.L, CI.R_main = CI.R,
                     FDR_main = adj.P.Val, dir_main = direction)]
sens_cmp <- merge(sens_cmp, deg_A[, .(gene, logFC_sensA = logFC, SE_sensA = SE, CI.L_sensA = CI.L,
                                      CI.R_sensA = CI.R, FDR_sensA = adj.P.Val)], by = "gene", all.x = TRUE)
sens_cmp[, dir_sensA := fifelse(is.na(logFC_sensA), NA_character_, fifelse(logFC_sensA > 0, "up", "down"))]
sens_cmp[, same_dir_sensA := dir_main == dir_sensA]
sens_cmp <- merge(sens_cmp, deg_B[, .(gene, logFC_sensB = logFC, SE_sensB = SE, CI.L_sensB = CI.L,
                                      CI.R_sensB = CI.R, FDR_sensB = adj.P.Val)], by = "gene", all.x = TRUE)
sens_cmp[, dir_sensB := fifelse(is.na(logFC_sensB), NA_character_, fifelse(logFC_sensB > 0, "up", "down"))]
sens_cmp[, same_dir_sensB := dir_main == dir_sensB]
fwrite(sens_cmp, file.path(DIR_RES_C, "GSE114007_DESeq2_sensitivity_comparison_DEGs_20261215.csv"))
log_msg("DESeq2 sensA same ", sum(sens_cmp$same_dir_sensA, na.rm=TRUE), "/", sum(!is.na(sens_cmp$same_dir_sensA)),
        " flip=", sum(sens_cmp$same_dir_sensA == FALSE, na.rm=TRUE))
log_msg("DESeq2 sensB same ", sum(sens_cmp$same_dir_sensB, na.rm=TRUE), "/", sum(!is.na(sens_cmp$same_dir_sensB)),
        " flip=", sum(sens_cmp$same_dir_sensB == FALSE, na.rm=TRUE))

rep117 <- fread(file.path(DIR_RES_C, "GSE117999_main_author10plus10_DEG_full.csv"))
cart_rep <- merge(
  deg[, .(gene, logFC_disc = logFC, CI.L_disc = CI.L, CI.R_disc = CI.R, dir_disc = direction, FDR_disc = adj.P.Val)],
  rep117[, .(gene, logFC_rep = logFC, CI.L_rep = CI.L, CI.R_rep = CI.R, FDR_rep = adj.P.Val, SE_rep = SE)],
  by = "gene", all.x = TRUE
)
cart_rep[, dir_rep := fifelse(is.na(logFC_rep), NA_character_, fifelse(logFC_rep > 0, "up", "down"))]
cart_rep[, direction_replicated := dir_disc == dir_rep]
fwrite(cart_rep, file.path(DIR_RES_C, "cartilage_replication_GSE117999_from_DESeq2_20261215.csv"))
log_msg("DESeq2->GSE117999 direction replicated ",
        sum(cart_rep$direction_replicated == TRUE, na.rm = TRUE), "/",
        sum(!is.na(cart_rep$direction_replicated)),
        " missing=", sum(is.na(cart_rep$logFC_rep)))

log_msg("DESeq2 GSE114007 block DONE")
