source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))
load(file.path(DIR_PROC, "phenotypes_20261215.RData"))

xlsx <- file.path(DIR_RAW, "GSE114007_raw_counts.xlsx")
norm <- as.data.frame(read_xlsx(xlsx, sheet = "Normal"))
oa <- as.data.frame(read_xlsx(xlsx, sheet = "OA"))
stopifnot(identical(norm$symbol, oa$symbol))
counts <- cbind(norm[, -1, drop = FALSE], oa[, -1, drop = FALSE])
rownames(counts) <- norm$symbol
counts <- as.matrix(counts)
storage.mode(counts) <- "numeric"
counts <- round(counts)
storage.mode(counts) <- "integer"
common <- intersect(colnames(counts), ph114$sample)
counts <- counts[, common, drop = FALSE]
ph114 <- ph114[match(common, sample)]
stopifnot(identical(colnames(counts), ph114$sample))
saveRDS(list(counts = counts, pheno = as.data.frame(ph114)),
        file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))
log_msg("GSE114007 counts genes=", nrow(counts), " samples=", ncol(counts))

gpl96 <- parse_gpl_annot_gz(file.path(DIR_GPL, "GPL96.annot.gz"))
gpl96 <- gpl96[!is.na(ID) & ID != "" & !startsWith(as.character(ID), "!")]
map96 <- gpl96[, .(ID = as.character(ID), gene = as.character(`Gene symbol`))]

parse_soft_gene_map <- function(soft_path) {
  tab <- parse_gpl_soft_table(soft_path)
  idc <- names(tab)[1]
  gcol <- names(tab)[grepl("gene.?symbol|Gene Symbol|GENE_SYMBOL", names(tab), ignore.case = TRUE)][1]
  if (is.na(gcol) || !length(gcol)) gcol <- names(tab)[grepl("SYMBOL", names(tab), ignore.case = TRUE)][1]
  log_msg("SOFT ", basename(soft_path), " gene col=", gcol, " ncol=", ncol(tab), " nrow=", nrow(tab))
  dt <- data.table(ID = as.character(tab[[idc]]), gene = as.character(tab[[gcol]]))
  dt <- dt[!is.na(ID) & ID != "" & !startsWith(ID, "!")]
  dt
}

map570 <- parse_soft_gene_map(file.path(DIR_GPL, "GPL570.soft.txt"))
map20844 <- parse_soft_gene_map(file.path(DIR_GPL, "GPL20844.soft.txt"))
saveRDS(list(map96=map96, map570=map570, map20844=map20844), file.path(DIR_PROC, "gpl_maps.rds"))

force_numeric_mat <- function(dt, cols) {
  # Always coerce via character scrub then data.matrix to avoid mixed-type as.matrix NA
  x <- as.data.frame(dt[, cols, with = FALSE], stringsAsFactors = FALSE)
  for (j in seq_along(x)) {
    if (!is.numeric(x[[j]])) {
      v <- trimws(as.character(x[[j]]))
      v <- gsub('^"|"$', "", v)
      v[v %in% c("", "null", "NULL", "NA", "N/A")] <- NA
      x[[j]] <- as.numeric(v)
    }
  }
  m <- data.matrix(x)
  colnames(m) <- cols
  m
}

prepare_array <- function(gse, map, pheno) {
  sm <- read_series_matrix(file.path(DIR_RAW, paste0(gse, "_series_matrix.txt.gz")))
  acc <- sm$meta$Sample_geo_accession
  if (is.null(acc)) stop("no Sample_geo_accession in ", gse)
  expr <- data.table::copy(sm$expr)
  sample_cols <- setdiff(names(expr), "ID")
  if (!all(sample_cols %in% acc) && length(acc) == length(sample_cols)) {
    setnames(expr, old = sample_cols, new = acc)
    sample_cols <- acc
  }
  keep_gsm <- as.character(pheno$GSM)
  use <- intersect(keep_gsm, names(expr))
  if (length(use) < length(keep_gsm)) {
    log_msg(gse, " missing GSMs in matrix: ", paste(setdiff(keep_gsm, names(expr)), collapse = ","))
  }
  mat <- force_numeric_mat(expr, use)
  log_msg(gse, " numeric matrix finite=", sum(is.finite(mat)), "/", length(mat),
          " max=", round(max(mat, na.rm = TRUE), 3))
  good_cols <- colSums(is.finite(mat)) > 0
  if (!all(good_cols)) {
    log_msg(gse, " dropping all-missing samples: ", paste(colnames(mat)[!good_cols], collapse=","))
    mat <- mat[, good_cols, drop = FALSE]
    use <- colnames(mat)
  }
  probes <- as.character(expr$ID)
  na_rows <- rowSums(!is.finite(mat)) > 0
  log_msg(gse, " rows with non-finite=", sum(na_rows), "/", nrow(mat))
  mat <- mat[!na_rows, , drop = FALSE]
  probes <- probes[!na_rows]
  genes <- map$gene[match(probes, map$ID)]
  log_msg(gse, " mapped genes non-NA=", sum(!is.na(genes) & genes != "" & genes != "---"), "/", length(genes))
  mat2 <- collapse_probes_to_genes(mat, probes, genes)
  mat2 <- ensure_log2(mat2, gse)
  if (any(!is.finite(mat2))) {
    for (i in seq_len(nrow(mat2))) {
      bad <- !is.finite(mat2[i, ])
      if (any(bad) && any(!bad)) mat2[i, bad] <- median(mat2[i, !bad], na.rm = TRUE)
    }
  }
  mat2 <- quantile_norm(mat2)
  ph <- as.data.frame(pheno[match(use, GSM)])
  ph$sample <- ph$GSM
  colnames(mat2) <- ph$sample
  saveRDS(list(expr = mat2, pheno = ph), file.path(DIR_PROC, paste0(gse, "_gene_expr.rds")))
  log_msg(gse, " gene matrix genes=", nrow(mat2), " samples=", ncol(mat2))
  invisible(list(expr = mat2, pheno = ph))
}

prepare_array("GSE117999", map20844, ph117_all)
prepare_array("GSE55457", map96, ph554)
prepare_array("GSE55235", map96, ph552)
prepare_array("GSE206848", map570, ph206)
prepare_array("GSE82107", map570, ph821)
log_msg("all matrices prepared")
