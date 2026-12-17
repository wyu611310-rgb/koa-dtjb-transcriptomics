## Shared configuration: repository root, data root, output folders and seed.
## Run every script from the repository root, for example:
##   Rscript 01_bulk_DE/02_prepare_samples.R
## KOA_REPO_ROOT  : repository root (default: current working directory)
## KOA_DATA_ROOT  : folder holding 02_raw_geo, 03_metadata and all outputs
##                  (default: the repository root; see README for the folder layout)
REPO_ROOT <- normalizePath(Sys.getenv("KOA_REPO_ROOT", unset = getwd()), mustWork = TRUE)
ROOT <- Sys.getenv("KOA_DATA_ROOT", unset = REPO_ROOT)
SCRIPT_DIR <- file.path(REPO_ROOT, "01_bulk_DE")
DIR_RAW <- file.path(ROOT, "02_raw_geo")
DIR_GPL <- file.path(DIR_RAW, "gpl")
DIR_META <- file.path(ROOT, "03_metadata")
DIR_PROC <- file.path(ROOT, "04_processed")
DIR_RES_C <- file.path(ROOT, "05_results", "cartilage")
DIR_RES_S <- file.path(ROOT, "05_results", "synovium")
DIR_RES_Q <- file.path(ROOT, "05_results", "qc")
DIR_FIG <- file.path(ROOT, "06_figures", "qc")
DIR_LOG <- file.path(ROOT, "07_logs")
FIG_ROOT <- file.path(ROOT, "07_figures_SR")
for (d in c(DIR_PROC, DIR_RES_C, DIR_RES_S, DIR_RES_Q, DIR_FIG, DIR_LOG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261215L
set.seed(SEED)
options(stringsAsFactors = FALSE)
options(timeout = 600)  # CollecTRI download from OmniPath can be slow
.userlib <- file.path(Sys.getenv("HOME"), "R/library")
if (dir.exists(.userlib)) .libPaths(c(.userlib, .libPaths()))
rm(.userlib)
log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = file.path(DIR_LOG, "run_20261215.log"), append = TRUE)
}

## TCMSP snapshot: an .rda file holding an object named "tcmsp" (see README, Data sources).
TCMSP_SNAPSHOT <- Sys.getenv("TCMSP_SNAPSHOT", unset = file.path(DIR_RAW, "tcmsp", "tcmnp_sysdata.rda"))

## AutoDock Vina executable (override with the VINA_BIN environment variable).
VINA_BIN <- Sys.getenv("VINA_BIN", unset = Sys.which("vina"))
