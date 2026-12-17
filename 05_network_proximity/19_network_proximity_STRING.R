## Network proximity on STRING v12.0
source("config/config.R")
suppressPackageStartupMessages({ library(data.table); library(igraph) })
DIR_NP <- file.path(ROOT, "05_results", "netpharm")
DIR_STR <- file.path(DIR_RAW, "STRING")
dir.create(DIR_NP, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

STRING_VERSION <- "v12.0"
SCORE_CUTOFF <- 400L
N_PERM <- 1000L
DEGREE_BINS <- 10L
PARAMS_NOTE <- "STRING v12.0; combined_score>=400; largest connected component; 1000 permutations; 10 degree bins; seed 20261215"

writeLines(c(
  "Network proximity parameters",
  paste("STRING_VERSION", STRING_VERSION),
  paste("SCORE_CUTOFF_combined", SCORE_CUTOFF),
  "NETWORK: giant component; undirected; combined_score",
  "DISTANCE: closest-distance mean (each drug node to nearest disease node)",
  "IMPLEMENTATION: multi-source BFS via auxiliary node (identical statistic to per-source min distance)",
  paste("N_PERM", N_PERM),
  paste("DEGREE_BINS", DEGREE_BINS),
  paste("SEED", SEED),
  "ONE_SIDED: closer_than_random; p=(sum(null_dc<=obs_dc)+1)/(n_perm+1)",
  "Reports with_overlap and without_overlap",
  "Tissue-expression background sensitivity when discovery bulk gene lists available",
  PARAMS_NOTE
), con = file.path(DIR_NP, "network_proximity_params_20261215.txt"))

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

drug <- unique(fread(file.path(DIR_NP, "TCMSP_12herbs_unique_targets_20261215.csv"))[[1]])
drug <- drug[!is.na(drug) & nzchar(drug)]
log_msg("TCMSP targets=", length(drug), " in network=", sum(drug %in% nodes))

cart <- fread(file.path(DIR_RES_C, "cartilage_DEGs_DESeq2_20261215.csv"))
syn <- fread(file.path(DIR_RES_S, "synovium_DEGs_20261215.csv"))
sets <- list(
  cartilage_up = cart[direction == "up", gene],
  cartilage_down = cart[direction == "down", gene],
  synovium_up = syn[direction == "up", gene],
  synovium_down = syn[direction == "down", gene]
)
for (nm in names(sets)) log_msg(nm, "=", length(sets[[nm]]))

# sanity: one closest_dc timing
t0 <- proc.time()[[3]]
tmpdc <- closest_dc(intersect(drug, nodes), intersect(sets$cartilage_up, nodes))
log_msg("timing one closest_dc=", round(proc.time()[[3]] - t0, 3), "s dc=", tmpdc)

res_list <- list()
for (nm in names(sets)) {
  for (rm in c(FALSE, TRUE)) {
    log_msg("RUN ", nm, " remove_overlap=", rm)
    res_list[[paste(nm, rm)]] <- prox_one(drug, sets[[nm]], nm, rm)
    print(res_list[[paste(nm, rm)]])
  }
}
res <- rbindlist(res_list, fill = TRUE)
res[, adj.P_BH_all8 := p.adjust(p_empirical, method = "BH")]
res[, adj.P_BH_within_overlap_mode := p.adjust(p_empirical, method = "BH"), by = .(remove_overlap)]
fwrite(res, file.path(DIR_NP, "network_proximity_STRING_results_20261215.csv"))

# Tissue background sensitivity
bg_cart <- rownames(readRDS(file.path(DIR_PROC, "GSE114007_counts_pheno.rds"))$counts)
bg_syn <- unique(c(
  rownames(readRDS(file.path(DIR_PROC, "GSE55457_gene_expr.rds"))$expr),
  rownames(readRDS(file.path(DIR_PROC, "GSE55235_gene_expr.rds"))$expr)
))

run_bg <- function(bg_genes, bg_name, set_names) {
  nod_bg <- intersect(nodes, bg_genes)
  log_msg("BG ", bg_name, " nodes=", length(nod_bg))
  if (length(nod_bg) < 500) return(NULL)
  g_bg <- induced_subgraph(g, nod_bg)
  deg_b <- degree(g_bg)
  br_b <- unique(as.numeric(quantile(deg_b, probs = seq(0, 1, length.out = DEGREE_BINS + 1))))
  bin_b <- setNames(as.integer(cut(deg_b, breaks = br_b, include.lowest = TRUE, labels = FALSE)), names(deg_b))
  pool_b <- split(names(deg_b), bin_b)
  out <- list()
  for (nm in set_names) {
    for (rm in c(FALSE, TRUE)) {
      log_msg("BG RUN ", nm, " rm=", rm)
      drug0 <- unique(drug); dis0 <- unique(sets[[nm]]); ov <- intersect(drug0, dis0)
      drug_u <- if (rm) setdiff(drug0, ov) else drug0
      dis_u <- if (rm) setdiff(dis0, ov) else dis0
      drug_m <- intersect(drug_u, names(deg_b))
      dis_m <- intersect(dis_u, names(deg_b))
      obs <- closest_dc(drug_m, dis_m, g_bg, names(deg_b))
      null_dc <- numeric(N_PERM)
      for (i in seq_len(N_PERM)) {
        if (i %% 200L == 0L) log_msg("  BG perm ", i)
        null_dc[i] <- closest_dc(
          sample_matched(drug_m, names(deg_b), bin_b, pool_b),
          sample_matched(dis_m, names(deg_b), bin_b, pool_b),
          g_bg, names(deg_b)
        )
      }
      null_dc <- null_dc[is.finite(null_dc)]
      z <- (obs - mean(null_dc)) / sd(null_dc)
      p_emp <- (sum(null_dc <= obs) + 1) / (length(null_dc) + 1)
      out[[paste(nm, rm)]] <- data.table(
        label = nm, remove_overlap = rm, background = bg_name, n_bg_nodes = length(nod_bg),
        n_overlap_symbols = length(ov),
        n_drug_in_network = length(drug_m), n_disease_in_network = length(dis_m),
        dc_obs = obs, dc_null_mean = mean(null_dc), dc_null_sd = sd(null_dc),
        z = z, p_empirical = p_emp, n_perm = length(null_dc)
      )
    }
  }
  rbindlist(out, fill = TRUE)
}

sens_c <- run_bg(bg_cart, "GSE114007_detected_genes", c("cartilage_up", "cartilage_down"))
sens_s <- run_bg(bg_syn, "GSE55457_U_GSE55235_detected_genes", c("synovium_up", "synovium_down"))
sens <- rbindlist(list(sens_c, sens_s), fill = TRUE)
if (nrow(sens)) {
  sens[, adj.P_BH := p.adjust(p_empirical, method = "BH")]
  fwrite(sens, file.path(DIR_NP, "network_proximity_tissueBackground_sensitivity_20261215.csv"))
} else {
  writeLines("Tissue background sensitivity skipped.",
             file.path(DIR_NP, "network_proximity_tissueBackground_sensitivity_SKIPPED_20261215.txt"))
}

fwrite(data.table(
  string_version = STRING_VERSION, score_cutoff = SCORE_CUTOFF,
  giant_nodes = length(nodes), giant_edges = ecount(g),
  drug_targets_input = length(drug), drug_targets_in_giant = sum(drug %in% nodes)
), file.path(DIR_NP, "network_proximity_network_stats_20261215.csv"))

log_msg("Network proximity DONE")
