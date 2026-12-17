## Prepare GSE255460 from per-library 10x in RAW.tar (do NOT read sc_counts.txt dense ~9.9G)
source("config/config.R")
DIR_SC <- file.path(ROOT, "05_results", "scrna")
DIR_RAW <- file.path(ROOT, "02_raw_geo/scRNA/GSE255460")
DIR_OUT <- file.path(DIR_RAW, "extracted/libraries_10x")
dir.create(DIR_OUT, recursive=TRUE, showWarnings=FALSE)
dir.create(DIR_SC, recursive=TRUE, showWarnings=FALSE)

raw_tar <- file.path(DIR_RAW, "GSE255460_RAW.tar")
flat <- file.path(DIR_RAW, "extracted/raw_flat")
if (!dir.exists(flat) || !length(list.files(flat))) {
  dir.create(flat, recursive=TRUE, showWarnings=FALSE)
  untar(raw_tar, exdir=flat)
}
files <- list.files(flat, full.names=FALSE)
pat <- "^(GSM[0-9]+)_(.+)_(barcodes|features|matrix)\\.(.+)$"
groups <- list()
for (f in files) {
  m <- regexec(pat, f)
  g <- regmatches(f, m)[[1]]
  if (length(g) == 0) next
  key <- paste(g[2], g[3], sep="__")
  if (is.null(groups[[key]])) groups[[key]] <- list(gsm=g[2], lib=g[3])
  groups[[key]][[g[4]]] <- f
}
rows <- list()
for (key in names(groups)) {
  x <- groups[[key]]
  if (is.null(x$barcodes) || is.null(x$features) || is.null(x$matrix)) next
  out <- file.path(DIR_OUT, paste0(x$gsm, "_", x$lib))
  dir.create(out, showWarnings=FALSE)
  file.copy(file.path(flat, x$barcodes), file.path(out, "barcodes.tsv.gz"), overwrite=TRUE)
  file.copy(file.path(flat, x$features), file.path(out, "features.tsv.gz"), overwrite=TRUE)
  file.copy(file.path(flat, x$matrix), file.path(out, "matrix.mtx.gz"), overwrite=TRUE)
  lib <- x$lib
  donor <- sub("-[0-9]+$", "", lib)
  group <- if (grepl("^OA", donor)) "OA" else "Control"
  rows[[key]] <- data.frame(gsm=x$gsm, library=lib, donor=donor, group=group, path=out, stringsAsFactors=FALSE)
}
map <- do.call(rbind, rows)
write.csv(map, file.path(DIR_SC, "GSE255460_library_to_donor_map_20261215.csv"), row.names=FALSE)
don <- aggregate(library ~ donor + group, data=map, FUN=function(z) paste(z, collapse=";"))
don$n_libraries <- sapply(strsplit(don$library, ";"), length)
write.csv(don, file.path(DIR_SC, "GSE255460_donor_from_RAW10x_20261215.csv"), row.names=FALSE)
writeLines(c(
  "GSE255460 prepared from RAW per-library 10x; dense sc_counts.txt (~9.9G) was NOT loaded.",
  paste("n_libraries", nrow(map)),
  paste("n_donors", length(unique(map$donor)))
), con=file.path(DIR_SC, "GSE255460_prepare_sparse_status_20261215.txt"))
message("GSE255460 prepare DONE libraries=", nrow(map), " donors=", length(unique(map$donor)))
print(don)
