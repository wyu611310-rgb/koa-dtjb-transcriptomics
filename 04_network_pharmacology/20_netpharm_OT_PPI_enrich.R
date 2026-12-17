## Open Targets intersection, STRING PPI, GO/KEGG
source("config/config.R")
suppressPackageStartupMessages({
  library(data.table); library(igraph)
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
})
DIR_NP <- file.path(ROOT, "05_results", "netpharm")
DIR_OUT <- file.path(ROOT, "05_results", "netpharm_stage4_20261216")
DIR_STR <- file.path(DIR_RAW, "STRING")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)
logf <- file.path(ROOT, "07_logs", "20_netpharm_stage4_20261216.log")
log_msg2 <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  cat(msg, "\n"); cat(msg, "\n", file = logf, append = TRUE)
}

## ---- 1. Load formula targets (after plasticizer record removal) and OT disease targets ----
uniq <- fread(file.path(DIR_NP, "TCMSP_12herbs_unique_targets_20261215.csv"))
formula_targets <- unique(toupper(uniq$Target))
ot <- fread(file.path(DIR_OUT, "OpenTargets_MONDO_0005416_all_targets_20261216.csv"))
ot[, symbol_u := toupper(approved_symbol)]
## collapse duplicate symbols keeping max score
ot_sym <- ot[, .(overall_score = max(overall_score),
                 ensembl_id = ensembl_id[which.max(overall_score)],
                 approved_name = approved_name[which.max(overall_score)]),
             by = .(approved_symbol = approved_symbol, symbol_u)]
disease_all <- unique(ot_sym$symbol_u)
log_msg2("formula_targets=", length(formula_targets),
         " OT_rows=", nrow(ot), " OT_unique_symbols=", length(disease_all))

## ---- 2. Main intersection (no score floor) ----
inter_main <- sort(intersect(formula_targets, disease_all))
fwrite(data.table(gene = inter_main), file.path(DIR_OUT, "intersection_formula_OTall_genes_20261216.csv"))
inter_ann <- ot_sym[symbol_u %in% inter_main][order(-overall_score)]
fwrite(inter_ann, file.path(DIR_OUT, "intersection_formula_OTall_annotated_20261216.csv"))
log_msg2("n_intersection_main=", length(inter_main))

## cartilage DEGs overlap with OT-intersection (for docking priority)
cart_ov <- fread(file.path(DIR_NP, "TCMSP_12herbs_overlap_cartilage_DEGs_genes_20261215.csv"))
cart_genes <- unique(toupper(cart_ov$gene))
inter_cart <- sort(intersect(inter_main, cart_genes))
fwrite(data.table(gene = inter_cart), file.path(DIR_OUT, "intersection_OTall_also_cartilage_DEGs_20261216.csv"))
log_msg2("n_intersection_also_cartilage_cand=", length(inter_cart))

## ---- 3. Sensitivity thresholds ----
sens_rows <- list()
for (thr in c(0.1, 0.2, 0.3, 0.5)) {
  dthr <- unique(ot_sym[overall_score >= thr]$symbol_u)
  ithr <- sort(intersect(formula_targets, dthr))
  rel_to_main <- data.table(
    gene = ithr,
    in_main_intersection = ithr %in% inter_main
  )
  fwrite(rel_to_main, file.path(DIR_OUT, sprintf("intersection_formula_OT_score_ge_%s_genes_20261216.csv", gsub("\\.", "p", as.character(thr)))))
  sens_rows[[length(sens_rows) + 1L]] <- data.table(
    score_threshold = thr,
    n_disease_targets = length(dthr),
    n_intersection = length(ithr),
    n_intersection_also_in_main = sum(ithr %in% inter_main),
    fraction_of_main_retained = if (length(inter_main)) round(sum(ithr %in% inter_main) / length(inter_main), 4) else NA_real_,
    n_main_lost = length(setdiff(inter_main, ithr))
  )
  log_msg2(sprintf("sens thr=%.1f disease=%d inter=%d retained_of_main=%d",
                   thr, length(dthr), length(ithr), sum(ithr %in% inter_main)))
}
sens <- rbindlist(sens_rows)
sens_main <- data.table(
  score_threshold = 0,
  n_disease_targets = length(disease_all),
  n_intersection = length(inter_main),
  n_intersection_also_in_main = length(inter_main),
  fraction_of_main_retained = 1,
  n_main_lost = 0
)
sens_all <- rbind(sens_main, sens)
fwrite(sens_all, file.path(DIR_OUT, "OpenTargets_threshold_sensitivity_summary_20261216.csv"))

## Venn-like counts for plotting
venn_counts <- data.table(
  set = c("formula_only", "disease_only", "intersection"),
  n = c(length(setdiff(formula_targets, disease_all)),
        length(setdiff(disease_all, formula_targets)),
        length(inter_main))
)
fwrite(venn_counts, file.path(DIR_OUT, "intersection_set_counts_20261216.csv"))
fwrite(data.table(
  formula_targets = length(formula_targets),
  OT_disease_targets_all = length(disease_all),
  intersection = length(inter_main),
  OT_rows_raw = nrow(ot)
), file.path(DIR_OUT, "intersection_summary_20261216.csv"))

## ---- 4. STRING PPI on intersection (v12.0, combined_score>=400) ----
STRING_VERSION <- "v12.0"
SCORE_CUTOFF <- 400L
links_f <- file.path(DIR_STR, "9606.protein.links.v12.0.txt.gz")
info_f <- file.path(DIR_STR, "9606.protein.info.v12.0.txt.gz")
alias_f <- file.path(DIR_STR, "9606.protein.aliases.v12.0.txt.gz")

log_msg2("Building STRING symbol map...")
info <- fread(info_f)
setnames(info, 1, "protein")
pref <- names(info)[grepl("preferred", names(info), ignore.case = TRUE)][1]
if (is.na(pref)) pref <- names(info)[2]
sym_map <- unique(info[, .(protein, symbol = get(pref))])
al <- fread(alias_f)
if (ncol(al) >= 3) setnames(al, 1:3, c("protein", "alias", "source")) else {
  setnames(al, 1:2, c("protein", "alias")); al[, source := NA_character_]
}
al_gn <- al[grepl("GeneName|HGNC|UniProt_GN", source, ignore.case = TRUE)]
al_map <- unique(al_gn[, .(protein, symbol = alias)])
sym_map <- rbind(sym_map, al_map[!protein %in% sym_map$protein], fill = TRUE)
sym_map <- sym_map[!is.na(symbol) & nzchar(symbol)]
sym_map <- sym_map[!duplicated(protein)]
sym_map[, symbol_u := toupper(symbol)]

log_msg2("Reading STRING links...")
links <- fread(links_f)
setnames(links, 1:3, c("protein1", "protein2", "combined_score"))
links <- links[combined_score >= SCORE_CUTOFF]
links <- merge(links, sym_map[, .(protein1 = protein, g1 = symbol_u)], by = "protein1")
links <- merge(links, sym_map[, .(protein2 = protein, g2 = symbol_u)], by = "protein2")
links <- links[!is.na(g1) & !is.na(g2) & g1 != g2]
## restrict to intersection genes
inter_u <- unique(inter_main)
sub <- links[g1 %in% inter_u & g2 %in% inter_u]
sub[, a := pmin(g1, g2)]
sub[, b := pmax(g1, g2)]
edges <- unique(sub[, .(a, b, combined_score = max(combined_score))], by = c("a", "b"))
fwrite(edges, file.path(DIR_OUT, "STRING_PPI_intersection_edges_20261216.csv"))
log_msg2("PPI edges among intersection=", nrow(edges))

g <- igraph::graph_from_data_frame(edges[, .(a, b)], directed = FALSE)
## hide isolates: only nodes with edges are in g; add isolates separately then drop
isolates <- setdiff(inter_u, igraph::V(g)$name)
g_full <- g
if (length(isolates)) g_full <- g_full + igraph::vertices(isolates)
## working network without isolates
g_conn <- g
comp <- igraph::components(g_conn)
log_msg2("PPI nodes_with_edges=", igraph::vcount(g_conn), " edges=", igraph::ecount(g_conn),
         " isolates_hidden=", length(isolates),
         " n_components=", comp$no, " giant=", max(comp$csize))

## topology
deg <- igraph::degree(g_conn)
btw <- igraph::betweenness(g_conn, directed = FALSE, normalized = TRUE)
cls <- igraph::closeness(g_conn, normalized = TRUE)
topo <- data.table(
  gene = names(deg),
  degree = as.numeric(deg),
  betweenness = as.numeric(btw[names(deg)]),
  closeness = as.numeric(cls[names(deg)]),
  in_cartilage_DEG = names(deg) %in% cart_genes
)
topo <- merge(topo, inter_ann[, .(gene = symbol_u, overall_score, ensembl_id)], by = "gene", all.x = TRUE)
topo <- topo[order(-degree, -betweenness)]
fwrite(topo, file.path(DIR_OUT, "STRING_PPI_intersection_topology_20261216.csv"))
fwrite(data.table(
  string_version = STRING_VERSION,
  score_cutoff = SCORE_CUTOFF,
  n_intersection_input = length(inter_u),
  n_nodes_with_edges = igraph::vcount(g_conn),
  n_edges = igraph::ecount(g_conn),
  n_isolates_hidden = length(isolates),
  n_components = comp$no,
  giant_component_size = max(comp$csize),
  isolates = paste(sort(isolates), collapse = ";")
), file.path(DIR_OUT, "STRING_PPI_intersection_network_stats_20261216.csv"))

## layout for plotting
set.seed(SEED)
lay <- igraph::layout_with_fr(g_conn)
layout_dt <- data.table(gene = igraph::V(g_conn)$name, x = lay[, 1], y = lay[, 2])
layout_dt <- merge(layout_dt, topo, by = "gene", all.x = TRUE)
fwrite(layout_dt, file.path(DIR_OUT, "STRING_PPI_intersection_layout_20261216.csv"))

## ---- 5. GO / KEGG enrichment ----
log_msg2("ID mapping for enrichment...")
eg <- bitr(inter_u, fromType = "SYMBOL", toType = c("ENTREZID", "ENSEMBL"), OrgDb = org.Hs.eg.db)
fwrite(eg, file.path(DIR_OUT, "intersection_ID_map_SYMBOL_ENTREZ_20261216.csv"))
log_msg2("mapped=", nrow(eg), " of ", length(inter_u))
gene_entrez <- unique(eg$ENTREZID)

ego_bp <- enrichGO(gene = gene_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                   readable = TRUE)
ego_mf <- enrichGO(gene = gene_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                   readable = TRUE)
ego_cc <- enrichGO(gene = gene_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                   readable = TRUE)
ekegg <- enrichKEGG(gene = gene_entrez, organism = "hsa", keyType = "ncbi-geneid",
                    pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

save_enrich <- function(obj, name) {
  if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
    fwrite(data.table(), file.path(DIR_OUT, paste0(name, "_20261216.csv")))
    log_msg2(name, " empty")
    return(invisible(NULL))
  }
  df <- as.data.table(as.data.frame(obj))
  fwrite(df, file.path(DIR_OUT, paste0(name, "_20261216.csv")))
  log_msg2(name, " n=", nrow(df))
  invisible(df)
}
bp <- save_enrich(ego_bp, "enrichGO_BP_intersection")
mf <- save_enrich(ego_mf, "enrichGO_MF_intersection")
cc <- save_enrich(ego_cc, "enrichGO_CC_intersection")
kg <- save_enrich(ekegg, "enrichKEGG_intersection")

## top terms summary
topn <- function(df, n = 15) {
  if (is.null(df) || !nrow(df)) return(data.table())
  head(df[order(p.adjust)], n)
}
top_sum <- rbindlist(list(
  if (!is.null(bp) && nrow(bp)) data.table(ontology = "GO_BP", topn(bp)[, .(ID, Description, Count, p.adjust, geneID)]),
  if (!is.null(mf) && nrow(mf)) data.table(ontology = "GO_MF", topn(mf)[, .(ID, Description, Count, p.adjust, geneID)]),
  if (!is.null(cc) && nrow(cc)) data.table(ontology = "GO_CC", topn(cc)[, .(ID, Description, Count, p.adjust, geneID)]),
  if (!is.null(kg) && nrow(kg)) data.table(ontology = "KEGG", topn(kg)[, .(ID, Description, Count, p.adjust, geneID)])
), fill = TRUE)
fwrite(top_sum, file.path(DIR_OUT, "enrichment_top15_summary_20261216.csv"))

## ---- 6. Docking target shortlist (structure check later) ----
## Priority: in cartilage DEGs OR top PPI degree
dock_shortlist <- topo[in_cartilage_DEG == TRUE | degree >= quantile(degree, 0.75)]
dock_shortlist <- dock_shortlist[order(-in_cartilage_DEG, -degree, -overall_score)]
fwrite(dock_shortlist, file.path(DIR_OUT, "docking_priority_targets_from_PPI_20261216.csv"))
log_msg2("docking_priority_targets=", nrow(dock_shortlist))

## compound partners for these targets from TCMSP pairs
pairs <- fread(file.path(DIR_NP, "TCMSP_12herbs_compound_targets_20261215.csv"))
pairs[, target_u := toupper(Target)]
pair_sub <- pairs[target_u %in% dock_shortlist$gene]
## active compounds already OB/DL filtered in this file
comp_deg <- pair_sub[, .(n_priority_targets = uniqueN(target_u),
                         targets = paste(sort(unique(target_u)), collapse = ";")),
                     by = .(MOL_ID, Molecule_name = if ("Molecule_name" %in% names(pair_sub)) Molecule_name else if ("MOL_NAME" %in% names(pair_sub)) MOL_NAME else NA_character_)]
# robust name column
nm_col <- intersect(c("Molecule_name", "MOL_NAME", "molecule_name", "name"), names(pair_sub))
if (length(nm_col)) {
  pair_sub[, mol_name := get(nm_col[1])]
} else {
  pair_sub[, mol_name := MOL_ID]
}
comp_rank <- pair_sub[, .(n_priority_targets = uniqueN(target_u),
                          n_herbs = uniqueN(formula_herb),
                          mol_name = mol_name[1],
                          targets = paste(sort(unique(target_u)), collapse = ";")),
                      by = MOL_ID][order(-n_priority_targets, -n_herbs)]
fwrite(comp_rank, file.path(DIR_OUT, "docking_priority_compounds_linked_20261216.csv"))
fwrite(pair_sub, file.path(DIR_OUT, "docking_priority_compound_target_pairs_20261216.csv"))

## session info
sink(file.path(DIR_OUT, "sessionInfo_stage4_enrich_20261216.txt"))
print(sessionInfo())
sink()
log_msg2("STAGE4 core analysis DONE")
print(sens_all)
print(head(topo, 20))
print(head(top_sum, 30))
