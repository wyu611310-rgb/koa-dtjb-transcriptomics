suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(edgeR)
  library(metafor)
  library(ggplot2)
  library(pheatmap)
  library(readxl)
  library(matrixStats)
})
HAS_DESEQ2 <- requireNamespace("DESeq2", quietly = TRUE)
log_msg("HAS_DESEQ2=", HAS_DESEQ2)

read_series_matrix <- function(gzfile) {
  lines <- readLines(gzfile, warn = FALSE)
  meta <- list()
  begin <- which(startsWith(lines, "!series_matrix_table_begin"))[1]
  if (is.na(begin)) stop("no series_matrix_table_begin in ", gzfile)
  for (line in lines[1:(begin - 1)]) {
    if (startsWith(line, "!Sample_")) {
      parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
      key <- sub("^!", "", parts[1])
      vals <- gsub("^\"|\"$", "", parts[-1])
      meta[[key]] <- vals
    }
  }
  end <- which(startsWith(lines, "!series_matrix_table_end"))[1]
  block <- if (is.na(end)) lines[(begin + 1):length(lines)] else lines[(begin + 1):(end - 1)]
  tab <- fread(text = paste(block, collapse = "\n"), sep = "\t", header = TRUE, quote = "\"")
  idcol <- names(tab)[1]
  setnames(tab, idcol, "ID")
  tab[, ID := gsub("^\"|\"$", "", as.character(ID))]
  setnames(tab, names(tab), gsub("^\"|\"$", "", names(tab)))
  list(meta = meta, expr = tab)
}

parse_gpl_annot_gz <- function(annot_gz) {
  lines <- readLines(annot_gz, warn = FALSE)
  hdr_i <- which(grepl("^ID\t", lines))[1]
  if (is.na(hdr_i)) stop("No ID header in ", annot_gz)
  end_i <- which(startsWith(lines, "!annotation_table_end"))[1]
  block <- if (is.na(end_i)) lines[hdr_i:length(lines)] else lines[hdr_i:(end_i - 1)]
  fread(text = paste(block, collapse = "\n"), sep = "\t", header = TRUE, quote = "", fill = TRUE)
}

parse_gpl_soft_table <- function(soft_txt) {
  lines <- readLines(soft_txt, warn = FALSE)
  begin <- which(startsWith(lines, "!platform_table_begin"))[1]
  if (is.na(begin)) stop("No platform_table_begin in ", soft_txt)
  end <- which(startsWith(lines, "!platform_table_end"))[1]
  block <- if (is.na(end)) lines[(begin + 1):length(lines)] else lines[(begin + 1):(end - 1)]
  fread(text = paste(block, collapse = "\n"), sep = "\t", header = TRUE, quote = "", fill = TRUE)
}

collapse_probes_to_genes <- function(expr_mat, probe_ids, gene_symbols) {
  stopifnot(length(probe_ids) == nrow(expr_mat), length(gene_symbols) == nrow(expr_mat))
  gene_symbols <- as.character(gene_symbols)
  probe_ids <- as.character(probe_ids)
  keep <- !is.na(gene_symbols) & gene_symbols != "" & gene_symbols != "---" & gene_symbols != "NA"
  expr_mat <- expr_mat[keep, , drop = FALSE]
  gene_symbols <- gene_symbols[keep]
  probe_ids <- probe_ids[keep]
  multi <- grepl("///", gene_symbols, fixed = TRUE) | grepl(";", gene_symbols, fixed = TRUE)
  expr_mat <- expr_mat[!multi, , drop = FALSE]
  gene_symbols <- gene_symbols[!multi]
  probe_ids <- probe_ids[!multi]
  m <- rowMeans(expr_mat, na.rm = TRUE)
  ord <- order(gene_symbols, -m)
  expr_mat <- expr_mat[ord, , drop = FALSE]
  gene_symbols <- gene_symbols[ord]
  probe_ids <- probe_ids[ord]
  keep2 <- !duplicated(gene_symbols)
  out <- expr_mat[keep2, , drop = FALSE]
  rownames(out) <- gene_symbols[keep2]
  attr(out, "probe_ids") <- probe_ids[keep2]
  out
}

ensure_log2 <- function(mat, label = "") {
  mx <- max(mat, na.rm = TRUE)
  med <- median(mat, na.rm = TRUE)
  if (mx > 100) {
    log_msg(label, ": detected linear intensities (max=", round(mx,2), "), applying log2(x+1)")
    return(log2(mat + 1))
  }
  log_msg(label, ": appear already log-scale (max=", round(mx,2), ", median=", round(med,2), "), no log transform")
  mat
}

quantile_norm <- function(mat) {
  normalizeQuantiles(mat)
}

write_deg <- function(df, path) {
  fwrite(df, path)
  log_msg("wrote ", path, " nrow=", nrow(df))
}

ci_from_se <- function(logFC, SE, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  data.frame(CI.L = logFC - z * SE, CI.R = logFC + z * SE)
}

qc_plots <- function(mat, pheno, prefix, out_fig = DIR_FIG, out_tab = DIR_RES_Q) {
  stopifnot(ncol(mat) == nrow(pheno))
  # Use top variable genes for PCA to avoid huge memory
  if (nrow(mat) > 5000) {
    v <- rowVars(mat, na.rm = TRUE)
    mat_pca <- mat[order(v, decreasing = TRUE)[1:5000], , drop = FALSE]
  } else mat_pca <- mat
  pcs <- prcomp(t(mat_pca), center = TRUE, scale. = TRUE)
  pcdf <- data.frame(sample = pheno$sample, group = pheno$group,
                     PC1 = pcs$x[,1], PC2 = pcs$x[,2])
  if ("platform" %in% names(pheno)) pcdf$platform <- pheno$platform
  fwrite(pcdf, file.path(out_tab, paste0(prefix, "_pca_coords.csv")))
  p <- ggplot(pcdf, aes(PC1, PC2, color = group)) +
    geom_point(size = 3) + theme_bw(base_size = 12) +
    ggtitle(paste0(prefix, " PCA"))
  ggsave(file.path(out_fig, paste0(prefix, "_PCA.pdf")), p, width = 7, height = 5)
  cors <- cor(mat_pca, use = "pairwise.complete.obs")
  ann <- data.frame(group = pheno$group)
  rownames(ann) <- pheno$sample
  pdf(file.path(out_fig, paste0(prefix, "_sample_correlation.pdf")), width = 8, height = 7)
  pheatmap(cors, annotation_col = ann, main = paste0(prefix, " sample correlation"))
  dev.off()
  p2 <- ggplot(data.frame(val = as.vector(mat_pca)), aes(x = val)) +
    geom_density() + theme_bw() + ggtitle(paste0(prefix, " expression density (top var genes)"))
  ggsave(file.path(out_fig, paste0(prefix, "_expr_density.pdf")), p2, width = 6, height = 4)
  invisible(pcdf)
}
