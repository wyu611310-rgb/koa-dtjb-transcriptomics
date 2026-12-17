## Hallmark GSVA activity scores per cohort, compared with limma
source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))
suppressPackageStartupMessages({
  library(GSVA)
  library(msigdbr)
  library(data.table)
  library(limma)
})
DIR_PATH <- file.path(ROOT, "05_results", "pathway")
dir.create(DIR_PATH, recursive = TRUE, showWarnings = FALSE)
log_msg("GSVA ", as.character(packageVersion("GSVA")))

# Hallmark
h <- msigdbr(species = "Homo sapiens", collection = "H")
gsets <- split(h$gene_symbol, h$gs_name)
log_msg("Hallmark sets=", length(gsets))

# Cohorts expression sources
get_expr_list <- function() {
  out <- list()
  # RNA-seq: use VST from saved DESeq2 if available, else logCPM from counts
  obj <- readRDS(file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))
  if (requireNamespace("DESeq2", quietly = TRUE)) {
    library(DESeq2)
    ph <- as.data.frame(obj$pheno)
    ph$group <- factor(ph$group, levels = c("Control","OA"))
    ph$platform <- factor(ph$platform)
    rownames(ph) <- ph$sample
    min_n <- min(sum(ph$group=="OA"), sum(ph$group=="Control"))
    keep <- rowSums(obj$counts >= 10) >= min_n
    dds <- DESeqDataSetFromMatrix(obj$counts[keep,], ph, ~ platform + group)
    dds <- estimateSizeFactors(dds)
    mat <- assay(vst(dds, blind = TRUE))
  } else {
    stop("DESeq2 required for GSE114007 GSVA input")
  }
  out[["GSE114007"]] <- list(expr = mat, pheno = ph)
  for (gse in c("GSE117999","GSE55457","GSE55235","GSE206848","GSE82107")) {
    o <- readRDS(file.path(DIR_PROC, paste0(gse, "_gene_expr.rds")))
    out[[gse]] <- list(expr = o$expr, pheno = o$pheno)
  }
  out
}

run_gsva_limma <- function(expr, pheno, prefix) {
  pheno$group <- factor(pheno$group, levels = c("Control","OA"))
  # filter genes present in sets
  genes <- rownames(expr)
  gsets2 <- lapply(gsets, function(g) intersect(g, genes))
  gsets2 <- gsets2[sapply(gsets2, length) >= 5]
  param <- gsvaParam(exprData = expr, geneSets = gsets2, kcdf = "Gaussian")
  es <- gsva(param, verbose = FALSE)
  es_mat <- as.matrix(es)
  design <- model.matrix(~ group, data = pheno)
  fit <- lmFit(es_mat, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "groupOA", number = Inf, sort.by = "P")
  tt$pathway <- rownames(tt)
  SE <- fit$stdev.unscaled[, "groupOA"] * sqrt(fit$s2.post)
  tt$SE <- SE[rownames(tt)]
  ci <- ci_from_se(tt$logFC, tt$SE)
  tt$CI.L <- ci$CI.L; tt$CI.R <- ci$CI.R
  dt <- as.data.table(tt)
  fwrite(dt, file.path(DIR_PATH, paste0(prefix, "_Hallmark_GSVA_limma.csv")))
  fwrite(as.data.table(es_mat, keep.rownames = "pathway"),
         file.path(DIR_PATH, paste0(prefix, "_Hallmark_GSVA_scores.csv")))
  log_msg(prefix, " GSVA pathways=", nrow(dt),
          " FDR<0.05=", sum(dt$adj.P.Val < 0.05, na.rm = TRUE))
  invisible(dt)
}

exprs <- get_expr_list()
for (nm in names(exprs)) {
  run_gsva_limma(exprs[[nm]]$expr, as.data.frame(exprs[[nm]]$pheno), paste0(nm, "_GSVA"))
}

log_msg("GSVA DONE")
