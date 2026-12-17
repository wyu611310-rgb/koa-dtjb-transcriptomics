source("config/config.R")
DIR_NP <- file.path(ROOT, "05_results", "netpharm")
dir.create(DIR_NP, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(data.table))
set.seed(20261215)
load(TCMSP_SNAPSHOT)
tcmsp <- as.data.table(tcmsp)
log_msg("TCMSP rows=", nrow(tcmsp))
herb_map <- data.table(
  formula_herb = c("羌活","独活","秦艽","当归","川芎","黄芪","粉葛","姜黄","炙甘草","威灵仙","盐牛膝","肉桂"),
  tcmsp_herb = c("羌活","独活","秦艽","当归","川芎","黄芪","葛根","姜黄","甘草","威灵仙","牛膝","肉桂"),
  mapping_note = c(rep("direct TCMSP entry",6), "Fenge mapped to Gegen proxy", "direct TCMSP entry", "Zhigancao mapped to Gancao proxy", "direct TCMSP entry", "Yanniuxi mapped to Niuxi proxy", "direct TCMSP entry")
)
cov <- herb_map[, .(
  formula_herb, tcmsp_herb, mapping_note,
  n_rows = sapply(tcmsp_herb, function(h) sum(tcmsp$Herb_cn_name == h)),
  n_mol = sapply(tcmsp_herb, function(h) uniqueN(tcmsp[Herb_cn_name == h, MOL_ID])),
  n_target = sapply(tcmsp_herb, function(h) uniqueN(tcmsp[Herb_cn_name == h & Target != "" & !is.na(Target), Target]))
)]
fwrite(cov, file.path(DIR_NP, "TCMSP_12herbs_coverage_20261215.csv"))
print(cov)
raw12 <- tcmsp[Herb_cn_name %in% herb_map$tcmsp_herb]
raw12 <- merge(raw12, herb_map, by.x = "Herb_cn_name", by.y = "tcmsp_herb", all.x = TRUE)
fwrite(raw12, file.path(DIR_NP, "TCMSP_12herbs_raw_records_20261215.csv"))
OB_CUT <- 30; DL_CUT <- 0.18
filt <- raw12[OB >= OB_CUT & DL >= DL_CUT]
plasticizer_pat <- "(?i)bisphenol|BPA|phthalate|plasticizer|dibutyl phthalate|diethyl phthalate|双酚"
filt[, is_plasticizer := grepl(plasticizer_pat, Molecule_name) | grepl(plasticizer_pat, MOL_ID)]
removed <- filt[is_plasticizer == TRUE]
fwrite(removed, file.path(DIR_NP, "TCMSP_12herbs_removed_plasticizer_records_20261215.csv"))
keep <- filt[is_plasticizer == FALSE]
fwrite(keep, file.path(DIR_NP, "TCMSP_12herbs_OBge30_DLge018_clean_20261215.csv"))
compounds <- unique(keep[, .(formula_herb, Herb_cn_name, mapping_note, MOL_ID, Molecule_name, OB, DL)])
targets <- unique(keep[Target != "" & !is.na(Target), .(formula_herb, Herb_cn_name, MOL_ID, Molecule_name, Target, Target_full_name)])
formula_targets <- sort(unique(targets$Target))
fwrite(compounds, file.path(DIR_NP, "TCMSP_12herbs_active_compounds_20261215.csv"))
fwrite(targets, file.path(DIR_NP, "TCMSP_12herbs_compound_targets_20261215.csv"))
fwrite(data.table(Target = formula_targets), file.path(DIR_NP, "TCMSP_12herbs_unique_targets_20261215.csv"))
summ <- data.table(
  n_formula_herbs = nrow(herb_map),
  n_herbs_found_in_TCMSP = sum(cov$n_rows > 0),
  n_raw_rows = nrow(raw12),
  n_after_OB_DL = nrow(filt),
  n_plasticizer_records_removed = nrow(removed),
  n_clean_rows = nrow(keep),
  n_active_compounds = uniqueN(compounds$MOL_ID),
  n_compound_target_pairs = nrow(targets),
  n_unique_targets = length(formula_targets),
  OB_cut = OB_CUT, DL_cut = DL_CUT,
  TCMSP_source = "tcmnp_sysdata.rda object tcmsp",
  TCMNP_package_installed = requireNamespace("TCMNP", quietly = TRUE)
)
fwrite(summ, file.path(DIR_NP, "TCMSP_12herbs_extraction_summary_20261215.csv"))
print(summ)
if (nrow(removed)) print(unique(removed[, .(Molecule_name, MOL_ID, Herb_cn_name)]))
drop_herbs <- c("葛根","甘草","牛膝")
keep_no_proxy <- keep[!Herb_cn_name %in% drop_herbs]
targets_no_proxy <- unique(keep_no_proxy$Target[keep_no_proxy$Target != "" & !is.na(keep_no_proxy$Target)])
sens <- data.table(
  n_targets_full12 = length(formula_targets),
  n_targets_without_3proxies = length(targets_no_proxy),
  n_overlap = length(intersect(formula_targets, targets_no_proxy)),
  jaccard = length(intersect(formula_targets, targets_no_proxy)) / length(unique(c(formula_targets, targets_no_proxy)))
)
fwrite(sens, file.path(DIR_NP, "TCMSP_12herbs_proxy_drop_sensitivity_20261215.csv"))
print(sens)

log_msg("09 DONE")
