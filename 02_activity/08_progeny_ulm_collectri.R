## PROGENy and CollecTRI activity scores with decoupleR::run_ulm, compared with limma
source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))
suppressPackageStartupMessages({
  library(data.table); library(limma); library(decoupleR); library(progeny); library(DESeq2)
})
DIR_PATH <- file.path(ROOT, "05_results", "pathway")
dir.create(DIR_PATH, recursive = TRUE, showWarnings = FALSE)
log_msg("decoupleR ", packageVersion("decoupleR"), " progeny ", packageVersion("progeny"))

# PROGENy network from package model
mod <- getModel("Human", top = 100)
prog_net <- rbindlist(lapply(colnames(mod), function(pw) {
  w <- mod[[pw]]
  nm <- rownames(mod)
  keep <- which(!is.na(w) & w != 0)
  data.table(source = pw, target = nm[keep], mor = as.numeric(w[keep]))
}))
fwrite(prog_net, file.path(DIR_PATH, "PROGENy_network_human_top100_20261215.csv"))

get_expr_list <- function() {
  out <- list()
  obj <- readRDS(file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))
  ph <- as.data.frame(obj$pheno)
  ph$group <- factor(ph$group, levels = c("Control", "OA"))
  ph$platform <- factor(ph$platform)
  rownames(ph) <- ph$sample
  min_n <- min(sum(ph$group == "OA"), sum(ph$group == "Control"))
  keep <- rowSums(obj$counts >= 10) >= min_n
  dds <- DESeqDataSetFromMatrix(obj$counts[keep, ], ph, ~ platform + group)
  dds <- estimateSizeFactors(dds)
  mat <- assay(vst(dds, blind = TRUE))
  out[["GSE114007"]] <- list(expr = mat, pheno = ph)
  for (gse in c("GSE117999", "GSE55457", "GSE55235", "GSE206848", "GSE82107")) {
    o <- readRDS(file.path(DIR_PROC, paste0(gse, "_gene_expr.rds")))
    ph2 <- as.data.frame(o$pheno)
    if (!"sample" %in% names(ph2)) ph2$sample <- colnames(o$expr)
    out[[gse]] <- list(expr = o$expr, pheno = ph2)
  }
  out
}

run_activity_ulm <- function(expr, pheno, network, prefix, label) {
  pheno <- as.data.frame(pheno)
  pheno$group <- factor(pheno$group, levels = c("Control", "OA"))
  if (!"sample" %in% names(pheno)) pheno$sample <- colnames(expr)
  mat <- as.matrix(expr)
  colnames(mat) <- pheno$sample
  act <- run_ulm(mat = mat, network = as.data.frame(network),
                 .source = "source", .target = "target", .mor = "mor", minsize = 5)
  wide <- dcast(as.data.table(act), source ~ condition, value.var = "score")
  score_mat <- as.matrix(wide[, -1, with = FALSE])
  rownames(score_mat) <- wide$source
  common <- intersect(colnames(score_mat), pheno$sample)
  score_mat <- score_mat[, common, drop = FALSE]
  pheno2 <- pheno[match(common, pheno$sample), ]
  fit <- eBayes(lmFit(score_mat, model.matrix(~ group, data = pheno2)))
  tt <- topTable(fit, coef = "groupOA", number = Inf, sort.by = "P")
  idcol <- if (label == "PROGENy") "pathway" else "TF"
  tt[[idcol]] <- rownames(tt)
  SE <- fit$stdev.unscaled[, "groupOA"] * sqrt(fit$s2.post)
  tt$SE <- SE[rownames(tt)]
  ci <- ci_from_se(tt$logFC, tt$SE)
  tt$CI.L <- ci$CI.L; tt$CI.R <- ci$CI.R
  fwrite(as.data.table(tt), file.path(DIR_PATH, paste0(prefix, "_", label, "_decoupleR_ulm_limma.csv")))
  fwrite(as.data.table(act), file.path(DIR_PATH, paste0(prefix, "_", label, "_decoupleR_ulm_scores_long.csv")))
  log_msg(prefix, " ", label, " ulm n=", nrow(tt), " FDR<0.05=", sum(tt$adj.P.Val < 0.05, na.rm = TRUE))
  invisible(as.data.table(tt))
}

exprs <- get_expr_list()
ulm_res <- list()
for (nm in names(exprs)) {
  ulm_res[[nm]] <- tryCatch(
    run_activity_ulm(exprs[[nm]]$expr, exprs[[nm]]$pheno, prog_net, paste0(nm, "_PROGENy"), "PROGENy"),
    error = function(e) { log_msg(nm, " PROGENy ulm FAIL: ", conditionMessage(e)); NULL }
  )
}



# ---- CollecTRI from rescued OmniPath static CSV ----
collectri_url <- "https://rescued.omnipathdb.org/CollecTRI.csv"
collectri_path <- file.path(DIR_PATH, "CollecTRI_network_human_rescued_omnipath_20261215.csv")
collectri_ok <- FALSE
tryCatch({
  download.file(collectri_url, collectri_path, mode = "wb", quiet = TRUE)
  net <- fread(collectri_path)
  log_msg("CollecTRI downloaded rows=", nrow(net), " cols=", paste(names(net), collapse = ","))
  # standardize to source, target, mor
  if (!all(c("source", "target") %in% names(net))) stop("CollecTRI missing source/target")
  if ("weight" %in% names(net)) net[, mor := as.numeric(weight)]
  else if ("mor" %in% names(net)) net[, mor := as.numeric(mor)]
  else stop("no weight/mor column")
  net2 <- net[, .(source, target, mor)]
  net2 <- net2[!is.na(source) & !is.na(target) & !is.na(mor) & source != "" & target != ""]
  fwrite(net2, file.path(DIR_PATH, "CollecTRI_network_human_for_decoupleR_20261215.csv"))
  collectri_ok <- TRUE
  for (nm in names(exprs)) {
    tryCatch({
      run_activity_ulm(exprs[[nm]]$expr, exprs[[nm]]$pheno, net2, paste0(nm, "_CollecTRI"), "CollecTRI")
    }, error = function(e) log_msg(nm, " CollecTRI ulm FAIL: ", conditionMessage(e)))
  }
}, error = function(e) {
  log_msg("CollecTRI download error: ", conditionMessage(e))
})

log_msg("08 DONE collectri_ok=", collectri_ok)
