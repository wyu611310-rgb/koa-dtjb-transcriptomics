source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))

# ---------- limma helper ----------
run_limma <- function(expr, pheno, prefix, out_dir) {
  pheno$group <- factor(pheno$group, levels = c("Control", "OA"))
  design <- model.matrix(~ group, data = pheno)
  fit <- lmFit(expr, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "groupOA", number = Inf, sort.by = "P")
  # SE for logFC: from fit$stdev.unscaled * fit$sigma * sqrt(fit$s2.post/fit$sigma^2) approx
  # limma: use fit$s2.post and unscaled
  coef_idx <- which(colnames(fit$coefficients) == "groupOA")
  SE <- fit$stdev.unscaled[, coef_idx] * sqrt(fit$s2.post)
  tt$SE <- SE[rownames(tt)]
  ci <- ci_from_se(tt$logFC, tt$SE)
  tt$CI.L <- ci$CI.L
  tt$CI.R <- ci$CI.R
  tt$gene <- rownames(tt)
  tt <- tt[, c("gene","logFC","SE","CI.L","CI.R","AveExpr","t","P.Value","adj.P.Val","B")]
  write_deg(as.data.table(tt), file.path(out_dir, paste0(prefix, "_DEG_full.csv")))
  # QC on expression
  qc_plots(expr, pheno, prefix)
  invisible(tt)
}

# ---------- edgeR / DESeq2 for GSE114007 ----------
run_rnaseq_edger <- function(counts, pheno, design_formula, prefix, out_dir) {
  pheno <- as.data.frame(pheno)
  pheno$group <- factor(pheno$group, levels = c("Control", "OA"))
  if ("platform" %in% all.vars(design_formula)) pheno$platform <- factor(pheno$platform)
  if ("sex" %in% all.vars(design_formula)) pheno$sex <- factor(pheno$sex)
  # low-expression filter: counts>=10 in at least min(n_OA,n_Ctrl) samples
  n_oa <- sum(pheno$group == "OA")
  n_ct <- sum(pheno$group == "Control")
  min_n <- min(n_oa, n_ct)
  keep <- rowSums(counts >= 10) >= min_n
  log_msg(prefix, " lowexpr filter keep ", sum(keep), "/", nrow(counts),
          " (counts>=10 in >=", min_n, " samples)")
  counts2 <- counts[keep, , drop = FALSE]
  dge <- DGEList(counts = counts2, samples = pheno)
  dge <- calcNormFactors(dge)
  design <- model.matrix(design_formula, data = pheno)
  dge <- estimateDisp(dge, design, robust = TRUE)
  fit <- glmQLFit(dge, design, robust = TRUE)
  # contrast OA vs Control = coef groupOA
  coef_name <- "groupOA"
  qlf <- glmQLFTest(fit, coef = coef_name)
  tt <- as.data.frame(topTags(qlf, n = Inf, sort.by = "PValue"))
  # SE from F/t approximation
  if ("t" %in% names(tt)) {
    se <- abs(tt$logFC / tt$t)
  } else if ("F" %in% names(tt)) {
    # F on 1 df ~ t^2; sign(logFC)*sqrt(F) ~ t
    se <- abs(tt$logFC) / sqrt(pmax(tt$F, .Machine$double.eps))
  } else {
    se <- rep(NA_real_, nrow(tt))
  }
  se[!is.finite(se)] <- NA_real_
  tt$SE <- se
  ci <- ci_from_se(tt$logFC, tt$SE)
  tt$CI.L <- ci$CI.L
  tt$CI.R <- ci$CI.R
  tt$gene <- rownames(tt)
  tt$adj.P.Val <- tt$FDR
  tt$P.Value <- tt$PValue
  out <- as.data.table(tt)[, .(gene, logFC, SE, CI.L, CI.R, logCPM, F, P.Value, adj.P.Val)]
  write_deg(out, file.path(out_dir, paste0(prefix, "_DEG_full.csv")))
  # VST-like for QC: cpm log
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)
  pheno$sample <- colnames(counts2)
  qc_plots(logcpm, pheno, prefix)
  invisible(out)
}

# ===== Cartilage discovery GSE114007 =====
obj <- readRDS(file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))
counts <- obj$counts
ph <- obj$pheno
# Main discovery: ~ platform + group
deg_main <- run_rnaseq_edger(counts, ph, ~ platform + group,
                             "GSE114007_main_platform_group", DIR_RES_C)
# Sensitivity A: ~ platform + age + sex + group
deg_sensA <- run_rnaseq_edger(counts, ph, ~ platform + age + sex + group,
                              "GSE114007_sensA_platform_age_sex_group", DIR_RES_C)
# Sensitivity B: age-overlap only
age_oa_min <- min(ph$age[ph$group=="OA"], na.rm=TRUE)
age_ct_max <- max(ph$age[ph$group=="Control"], na.rm=TRUE)
# overlap interval = intersection of ranges
ov_lo <- max(min(ph$age[ph$group=="Control"], na.rm=TRUE), min(ph$age[ph$group=="OA"], na.rm=TRUE))
ov_hi <- min(max(ph$age[ph$group=="Control"], na.rm=TRUE), max(ph$age[ph$group=="OA"], na.rm=TRUE))
log_msg("GSE114007 age overlap [", ov_lo, ",", ov_hi, "]")
ph_ov <- ph[ph$age >= ov_lo & ph$age <= ov_hi, ]
counts_ov <- counts[, ph_ov$sample, drop = FALSE]
log_msg("overlap n Control=", sum(ph_ov$group=="Control"), " OA=", sum(ph_ov$group=="OA"))
fwrite(as.data.table(ph_ov), file.path(DIR_META, "GSE114007_age_overlap_samples.csv"))
if (sum(ph_ov$group=="Control") >= 2 && sum(ph_ov$group=="OA") >= 2 &&
    length(unique(ph_ov$platform[ph_ov$group=="Control"])) >= 1) {
  # if platform unbalanced, still try ~ platform + group; if singular, fallback ~ group
  ok <- TRUE
  deg_sensB <- tryCatch(
    run_rnaseq_edger(counts_ov, ph_ov, ~ platform + group,
                     "GSE114007_sensB_ageOverlap_platform_group", DIR_RES_C),
    error = function(e) {
      log_msg("sensB platform model failed: ", conditionMessage(e), " ; fallback ~ group")
      run_rnaseq_edger(counts_ov, ph_ov, ~ group,
                       "GSE114007_sensB_ageOverlap_group_only", DIR_RES_C)
    }
  )
} else {
  log_msg("sensB skipped: insufficient samples in overlap")
}

# ===== GSE117999 limma =====
obj117 <- readRDS(file.path(DIR_PROC, "GSE117999_gene_expr.rds"))
# main author 10+10
ph_main <- fread(file.path(DIR_META, "GSE117999_inclusion_main_author10plus10.csv"))
use <- intersect(obj117$pheno$sample, ph_main$GSM)
expr_main <- obj117$expr[, use, drop = FALSE]
pheno_main <- obj117$pheno[match(use, obj117$pheno$sample), ]
run_limma(expr_main, pheno_main, "GSE117999_main_author10plus10", DIR_RES_C)
# all 24
run_limma(obj117$expr, obj117$pheno, "GSE117999_all24", DIR_RES_C)

# ===== Synovium four cohorts =====
for (gse in c("GSE55457","GSE55235","GSE206848","GSE82107")) {
  obj <- readRDS(file.path(DIR_PROC, paste0(gse, "_gene_expr.rds")))
  run_limma(obj$expr, obj$pheno, paste0(gse, "_main"), DIR_RES_S)
}

log_msg("DEG+QC done")
