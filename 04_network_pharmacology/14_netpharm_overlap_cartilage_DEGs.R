## Network pharmacology steps that do not need the Open Targets disease target list
## Overlap TCMSP 12-herb targets with cartilage DEGs (DESeq2); bipartite degree stats
source("config/config.R")
suppressPackageStartupMessages({ library(data.table); library(igraph) })
DIR_NP <- file.path(ROOT, "05_results", "netpharm")
dir.create(DIR_NP, recursive=TRUE, showWarnings=FALSE)

ct <- fread(file.path(DIR_NP, "TCMSP_12herbs_compound_targets_20261215.csv"))
uniq <- fread(file.path(DIR_NP, "TCMSP_12herbs_unique_targets_20261215.csv"))
deg <- fread(file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
# TCMSP sometimes has alias duplicates (PGR/PR); normalize to uppercase symbol
ct[, target_symbol := toupper(Target)]
deg[, gene_u := toupper(gene)]
herb_targets <- unique(ct$target_symbol)
deg_genes <- unique(deg$gene_u)
inter <- intersect(herb_targets, deg_genes)
fwrite(data.table(gene=sort(inter)), file.path(DIR_NP, "TCMSP_12herbs_overlap_cartilage_DEGs_genes_20261215.csv"))

ov <- deg[gene_u %in% inter]
fwrite(ov, file.path(DIR_NP, "TCMSP_12herbs_overlap_cartilage_DEGs_full_20261215.csv"))

by_herb <- ct[, .(n_targets=uniqueN(target_symbol),
                  n_overlap_DEG=uniqueN(target_symbol[target_symbol %in% inter])),
              by=.(formula_herb, Herb_cn_name)]
fwrite(by_herb[order(-n_overlap_DEG)], file.path(DIR_NP, "TCMSP_12herbs_perHerb_overlap_cartilage_DEGs_20261215.csv"))

# Bipartite compound-target degree on full clean pairs (not disease-filtered)
pairs <- unique(ct[, .(MOL_ID, Molecule_name, target_symbol)])
g <- graph_from_data_frame(pairs[, .(MOL_ID, target_symbol)], directed=FALSE)
V(g)$type <- ifelse(V(g)$name %in% pairs$MOL_ID, "compound", "target")
deg <- degree(g)
deg_dt <- data.table(name=names(deg), degree=as.integer(deg),
                     node_type=ifelse(names(deg) %in% pairs$MOL_ID, "compound", "target"))
fwrite(deg_dt[order(-degree)], file.path(DIR_NP, "TCMSP_12herbs_bipartite_degree_20261215.csv"))
top_t <- deg_dt[node_type=="target"][order(-degree)][1:30]
top_t[, in_cartilage_DEG := name %in% inter]
fwrite(top_t, file.path(DIR_NP, "TCMSP_12herbs_top30_target_degree_20261215.csv"))

# Overlap-only bipartite (herb compounds linked to overlap genes)
pairs_ov <- pairs[target_symbol %in% inter]
g2 <- graph_from_data_frame(pairs_ov[, .(MOL_ID, target_symbol)], directed=FALSE)
deg2 <- degree(g2)
deg2_dt <- data.table(name=names(deg2), degree=as.integer(deg2),
                      node_type=ifelse(names(deg2) %in% pairs_ov$MOL_ID, "compound", "target"))
fwrite(deg2_dt[order(-degree)], file.path(DIR_NP, "TCMSP_12herbs_overlapCand_bipartite_degree_20261215.csv"))

summary <- data.table(
  item = c("n_unique_TCMSP_targets","n_cartilage_DEGs","n_overlap",
           "overlap_fraction_of_TCMSP","overlap_fraction_of_DEGs",
           "n_compound_target_pairs","n_active_compounds_in_pairs",
           "OpenTargets_threshold","OpenTargets_disease_list"),
  value = c(length(herb_targets), length(deg_genes), length(inter),
            round(length(inter)/length(herb_targets), 4),
            round(length(inter)/length(deg_genes), 4),
            nrow(pairs), uniqueN(pairs$MOL_ID),
            "not used in this step", "not used in this step")
)
fwrite(summary, file.path(DIR_NP, "TCMSP_12herbs_netpharm_progress_summary_20261215.csv"))


print(summary)
print(by_herb[order(-n_overlap_DEG)])
log_msg("netpharm non-OT steps DONE overlap=", length(inter))
