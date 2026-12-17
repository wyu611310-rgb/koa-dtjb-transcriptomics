source("config/config.R")
source(file.path(SCRIPT_DIR, "01_utils.R"))

read_audit <- function(gse) {
  f <- file.path(DIR_META, paste0(gse, "_sample_audit.csv"))
  dt <- fread(f, encoding = "UTF-8")
  dt
}

# ---- GSE114007 phenotype ----
a114 <- read_audit("GSE114007")
# map title to covariates
ph114 <- a114[, .(
  GSM = GSM,
  sample_title = sample_title,
  group_raw = group_final,
  platform = GPL,
  age = as.numeric(age),
  sex = sex,
  grade = grade
)]
ph114[, group := fifelse(group_raw == "OA", "OA", fifelse(group_raw == "Control", "Control", "EXCLUDE"))]
ph114 <- ph114[group %in% c("OA", "Control")]
# sample names in xlsx use titles
ph114[, sample := sample_title]
fwrite(ph114, file.path(DIR_META, "GSE114007_inclusion_main.csv"))
log_msg("GSE114007 inclusion OA=", sum(ph114$group=="OA"), " Control=", sum(ph114$group=="Control"))

# ---- GSE117999 ----
a117 <- read_audit("GSE117999")
ph117 <- a117[, .(
  GSM = GSM,
  sample_title = sample_title,
  group_raw = group_final,
  donor = donor_id,
  note = note,
  age = as.numeric(age),
  sex = sex
)]
ph117[, group := fifelse(grepl("^OA", group_raw), "OA", "Control")]
ph117[, author_exclude := donor %in% c("P4-010","P4-012","P4-104","P4-108") |
                         grepl("not in the final analysis", note)]
ph117_main <- ph117[author_exclude == FALSE]
ph117_all <- copy(ph117)
fwrite(ph117_main, file.path(DIR_META, "GSE117999_inclusion_main_author10plus10.csv"))
fwrite(ph117_all, file.path(DIR_META, "GSE117999_inclusion_all24_sensitivity.csv"))
log_msg("GSE117999 main=", nrow(ph117_main), " all=", nrow(ph117_all),
        " excluded=", sum(ph117$author_exclude))

# ---- Synovium audits ----
prep_syn <- function(gse) {
  a <- read_audit(gse)
  ph <- a[, .(
    GSM = GSM,
    sample_title = sample_title,
    group_raw = group_final,
    platform = GPL,
    note = note
  )]
  ph[, group := fifelse(group_raw == "OA", "OA",
                 fifelse(group_raw %in% c("Control", "Control (APM)"), "Control", "EXCLUDE"))]
  ph_inc <- ph[group %in% c("OA","Control")]
  fwrite(ph_inc, file.path(DIR_META, paste0(gse, "_inclusion_main.csv")))
  log_msg(gse, " inclusion OA=", sum(ph_inc$group=="OA"), " Control=", sum(ph_inc$group=="Control"),
          " excluded_from_series=", sum(ph$group=="EXCLUDE"))
  ph_inc
}
ph554 <- prep_syn("GSE55457")
ph552 <- prep_syn("GSE55235")
ph206 <- prep_syn("GSE206848")
ph821 <- prep_syn("GSE82107")

save(ph114, ph117_main, ph117_all, ph554, ph552, ph206, ph821,
     file = file.path(DIR_PROC, "phenotypes_20261215.RData"))
log_msg("phenotypes saved")
