## Proxy-herb drop sensitivity — network proximity only 
## Network construction and prox_one copied unchanged from 19_network_proximity_STRING.R.
## Parameters: STRING v12.0, combined_score>=400, giant component,
## closest-distance mean, 1000 permutations, 10 degree bins, seed 20261215, one-sided closer-than-random.
source("config/config.R")
suppressPackageStartupMessages({ library(data.table); library(igraph) })
DIR_NP <- file.path(ROOT, "05_results", "netpharm")
DIR_STR <- file.path(DIR_RAW, "STRING")
set.seed(SEED)
STRING_VERSION <- "v12.0"; SCORE_CUTOFF <- 400L; N_PERM <- 1000L; DEGREE_BINS <- 10L
PARAMS_NOTE <- "STRING v12.0; combined_score>=400; largest connected component; 1000 permutations; 10 degree bins; seed 20261215"

links_f <- file.path(DIR_STR, "9606.protein.links.v12.0.txt.gz")
info_f <- file.path(DIR_STR, "9606.protein.info.v12.0.txt.gz")
alias_f <- file.path(DIR_STR, "9606.protein.aliases.v12.0.txt.gz")

log_msg("Building symbol map...")
info <- fread(info_f)
setnames(info, 1, "protein")
pref <- names(info)[grepl("preferred", names(info), ignore.case = TRUE)][1]
if (is.na(pref)) pref <- names(info)[2]
sym_map <- unique(info[, .(protein, symbol = get(pref))])
al <- fread(alias_f)
if (grepl("string_protein_id", names(al)[1], ignore.case = TRUE) || grepl("^#", names(al)[1])) {
  setnames(al, c("protein", "alias", "source"))
} else if (ncol(al) >= 3) {
  setnames(al, 1:3, c("protein", "alias", "source"))
} else {
  setnames(al, 1:2, c("protein", "alias")); al[, source := NA_character_]
}
al_gn <- al[grepl("GeneName|HGNC|UniProt_GN", source, ignore.case = TRUE)]
al_map <- unique(al_gn[, .(protein, symbol = alias)])
sym_map <- rbind(sym_map, al_map[!protein %in% sym_map$protein], fill = TRUE)
sym_map <- sym_map[!is.na(symbol) & nzchar(symbol)]
sym_map <- sym_map[!duplicated(protein)]
log_msg("symbol map proteins=", nrow(sym_map))

log_msg("Reading links...")
links <- fread(links_f)
setnames(links, 1:3, c("protein1", "protein2", "combined_score"))
links <- links[combined_score >= SCORE_CUTOFF]
links <- merge(links, sym_map[, .(protein1 = protein, g1 = symbol)], by = "protein1")
links <- merge(links, sym_map[, .(protein2 = protein, g2 = symbol)], by = "protein2")
links <- links[!is.na(g1) & !is.na(g2) & g1 != g2]
links[, a := pmin(g1, g2)]
links[, b := pmax(g1, g2)]
edges <- unique(links[, .(a, b)])
log_msg("symbol edges=", nrow(edges))
rm(links, al, al_gn, al_map, info); gc(verbose = FALSE)

g <- graph_from_data_frame(edges, directed = FALSE)
rm(edges); gc(verbose = FALSE)
comp <- components(g)
g <- induced_subgraph(g, V(g)[comp$membership == which.max(comp$csize)])
nodes <- V(g)$name
deg <- degree(g)
log_msg("giant nodes=", length(nodes), " edges=", ecount(g))

br <- unique(as.numeric(quantile(deg, probs = seq(0, 1, length.out = DEGREE_BINS + 1))))
node_bin <- setNames(as.integer(cut(deg, breaks = br, include.lowest = TRUE, labels = FALSE)), names(deg))
bins_pool <- split(nodes, node_bin[nodes])

# Closest-distance mean via ONE multi-source BFS (aux node -> all T)
closest_dc <- function(S, T, graph = g, nod = nodes) {
  S <- intersect(unique(S), nod)
  T <- intersect(unique(T), nod)
  if (!length(S) || !length(T)) return(NA_real_)
  # If S nodes are already in T, distance 0 for those
  g2 <- graph
  aux <- "__prox_src__"
  g2 <- add_vertices(g2, 1, name = aux)
  # edges aux-T
  g2 <- add_edges(g2, as.vector(rbind(aux, T)))
  d <- as.numeric(distances(g2, v = aux, to = S, weights = NA))
  d <- d - 1  # remove aux hop
  mean(d[is.finite(d)], na.rm = TRUE)
}

sample_matched <- function(set, nod = nodes, bins = node_bin, pools = bins_pool) {
  set <- intersect(set, nod)
  n <- length(set)
  if (!n) return(character(0))
  sb <- bins[set]
  out <- character(n)
  pos <- 1L
  for (b in unique(as.character(sb))) {
    n_need <- sum(as.character(sb) == b)
    pool <- pools[[b]]
    if (is.null(pool) || !length(pool)) pool <- nod
    out[pos:(pos + n_need - 1L)] <- sample(pool, n_need, replace = length(pool) < n_need)
    pos <- pos + n_need
  }
  out
}

prox_one <- function(drug, disease, label, remove_overlap, graph = g, nod = nodes,
                     bins = node_bin, pools = bins_pool) {
  drug0 <- unique(as.character(drug))
  dis0 <- unique(as.character(disease))
  ov <- intersect(drug0, dis0)
  drug_u <- if (remove_overlap) setdiff(drug0, ov) else drug0
  dis_u <- if (remove_overlap) setdiff(dis0, ov) else dis0
  drug_m <- intersect(drug_u, nod)
  dis_m <- intersect(dis_u, nod)
  obs <- closest_dc(drug_m, dis_m, graph, nod)
  if (!is.finite(obs) || !length(drug_m) || !length(dis_m)) {
    return(data.table(
      label = label, remove_overlap = remove_overlap,
      n_drug_input = length(drug0), n_disease_input = length(dis0),
      n_overlap_symbols = length(ov),
      n_drug_in_network = length(drug_m), n_disease_in_network = length(dis_m),
      dc_obs = NA_real_, dc_null_mean = NA_real_, dc_null_sd = NA_real_,
      z = NA_real_, p_empirical = NA_real_, n_perm = 0L, note = "insufficient mapped nodes"
    ))
  }
  null_dc <- numeric(N_PERM)
  for (i in seq_len(N_PERM)) {
    if (i %% 100L == 0L) log_msg("  perm ", i, "/", N_PERM, " ", label, " rm_ov=", remove_overlap)
    null_dc[i] <- closest_dc(
      sample_matched(drug_m, nod, bins, pools),
      sample_matched(dis_m, nod, bins, pools),
      graph, nod
    )
  }
  null_dc <- null_dc[is.finite(null_dc)]
  z <- (obs - mean(null_dc)) / sd(null_dc)
  p_emp <- (sum(null_dc <= obs) + 1) / (length(null_dc) + 1)
  data.table(
    label = label, remove_overlap = remove_overlap,
    n_drug_input = length(drug0), n_disease_input = length(dis0),
    n_overlap_symbols = length(ov),
    n_drug_in_network = length(drug_m), n_disease_in_network = length(dis_m),
    dc_obs = obs, dc_null_mean = mean(null_dc), dc_null_sd = sd(null_dc),
    z = z, p_empirical = p_emp, n_perm = length(null_dc), note = PARAMS_NOTE
  )
}


# ---------------- proxy-drop sensitivity ----------------
ct <- fread(file.path(DIR_NP, "TCMSP_12herbs_compound_targets_20261215.csv"))
full_file <- fread(file.path(DIR_NP, "TCMSP_12herbs_unique_targets_20261215.csv"))
full_targets <- unique(full_file[[1]]); full_targets <- full_targets[!is.na(full_targets) & nzchar(full_targets)]
ct_targets <- unique(ct$Target)
log_msg("full unique_targets file rows=", nrow(full_file), " unique=", length(full_targets),
        " ; compound_targets unique=", length(ct_targets),
        " ; identical sets=", setequal(full_targets, ct_targets))

drop_defs <- list(
  drop_fenge_gegen   = "粉葛",
  drop_zhigancao_gancao = "炙甘草",
  drop_yanniuxi_niuxi = "盐牛膝",
  drop_all3_proxies  = c("粉葛", "炙甘草", "盐牛膝")
)
set_rows <- list(); tgt_sets <- list(full12 = full_targets)
for (nm in names(drop_defs)) {
  dropped <- drop_defs[[nm]]
  sub <- ct[!formula_herb %in% dropped]
  tg <- sort(unique(sub$Target))
  tgt_sets[[nm]] <- tg
  set_rows[[nm]] <- data.table(
    scenario = nm, dropped_formula_herbs = paste(dropped, collapse = ";"),
    n_targets = length(tg), n_targets_in_giant = sum(tg %in% nodes),
    n_full12_unique = length(full_targets),
    n_overlap_with_full12 = length(intersect(tg, full_targets)),
    n_lost_vs_full12 = length(setdiff(full_targets, tg)),
    jaccard_with_full12 = length(intersect(tg, full_targets)) / length(unique(c(tg, full_targets))),
    lost_targets = paste(sort(setdiff(full_targets, tg)), collapse = ";")
  )
}
set_tab <- rbindlist(set_rows)
fwrite(set_tab, file.path(DIR_NP, "network_proximity_proxyDrop_targetSets_20261215.csv"))
print(set_tab[, !"lost_targets"])
for (nm in names(tgt_sets)) fwrite(data.table(Target = tgt_sets[[nm]]),
  file.path(DIR_NP, paste0("network_proximity_proxyDrop_targets_", nm, "_20261215.csv")))

cart <- fread(file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
syn <- fread(file.path(DIR_RES_S, "synovium_DEGs_20261215.csv"))
sets <- list(
  cartilage_up = cart[direction == "up", gene],
  cartilage_down = cart[direction == "down", gene],
  synovium_up = syn[direction == "up", gene],
  synovium_down = syn[direction == "down", gene]
)

# each scenario starts from the same seed used by the main analysis
res_list <- list()
for (sc in names(tgt_sets)) {
  set.seed(SEED)
  for (nm in names(sets)) {
    for (rmo in c(FALSE, TRUE)) {
      log_msg("RUN ", sc, " ", nm, " remove_overlap=", rmo)
      r <- prox_one(tgt_sets[[sc]], sets[[nm]], nm, rmo)
      r[, scenario := sc]
      res_list[[paste(sc, nm, rmo)]] <- r
      print(r[, .(scenario, label, remove_overlap, n_drug_in_network, dc_obs, dc_null_mean, z, p_empirical)])
    }
  }
}
res <- rbindlist(res_list, fill = TRUE)
res[, adj.P_BH_within_scenario8 := p.adjust(p_empirical, method = "BH"), by = scenario]
setcolorder(res, c("scenario", setdiff(names(res), "scenario")))
fwrite(res, file.path(DIR_NP, "network_proximity_proxyDrop_sensitivity_results_20261215.csv"))

# compare with completed main analysis
main <- fread(file.path(DIR_NP, "network_proximity_STRING_results_20261215.csv"))
full_re <- res[scenario == "full12"]
rep_chk <- merge(full_re[, .(label, remove_overlap, dc_obs, z, p_empirical)],
                 main[, .(label, remove_overlap, dc_obs_main = dc_obs, z_main = z, p_main = p_empirical)],
                 by = c("label", "remove_overlap"))
rep_chk[, identical_to_main := abs(dc_obs - dc_obs_main) < 1e-12 & abs(z - z_main) < 1e-9 & abs(p_empirical - p_main) < 1e-12]
fwrite(rep_chk, file.path(DIR_NP, "network_proximity_proxyDrop_full12_reproduction_check_20261215.csv"))
print(rep_chk)

cmp <- merge(
  res[scenario != "full12", .(scenario, label, remove_overlap, n_drug_input, n_overlap_symbols,
                              n_drug_in_network, n_disease_in_network, dc_obs, dc_null_mean, z, p_empirical,
                              adj.P_BH_within_scenario8)],
  main[, .(label, remove_overlap, dc_obs_full12 = dc_obs, z_full12 = z, p_full12 = p_empirical,
           adjP_all8_full12 = adj.P_BH_all8)],
  by = c("label", "remove_overlap"))
mn <- main[, .(label, remove_overlap, closer_full12 = dc_obs < dc_null_mean)]
cmp <- merge(cmp, mn, by = c("label", "remove_overlap"))
cmp[, closer_than_random := dc_obs < dc_null_mean]
cmp[, z_sign := sign(z)]
cmp[, z_sign_full12 := sign(z_full12)]
cmp[, direction_consistent := closer_than_random == closer_full12]
cmp[, z_sign_consistent := z_sign == z_sign_full12]
cmp[, sig05_consistent := (p_empirical < 0.05) == (p_full12 < 0.05)]
setorder(cmp, scenario, label, remove_overlap)
fwrite(cmp, file.path(DIR_NP, "network_proximity_proxyDrop_comparison_vs_full12_20261215.csv"))
print(cmp[, .(scenario, label, remove_overlap, dc_obs = round(dc_obs, 4), z = round(z, 3), p = round(p_empirical, 4),
              z_full12 = round(z_full12, 3), p_full12 = round(p_full12, 4), direction_consistent, z_sign_consistent, sig05_consistent)])
log_msg("Proxy-drop proximity sensitivity DONE")
