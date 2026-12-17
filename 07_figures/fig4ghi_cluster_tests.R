## Fig. 4g-i: cluster-wise pseudobulk tests and donor-level expression of representative DEGs
source("07_figures/00_common_theme_SR.R")
CHK <- function(...) invisible(TRUE)
suppressPackageStartupMessages(library(edgeR))
SC <- file.path(RES, "scrna")
cart_deg_list <- fread(file.path(RES, "cartilage/cartilage_DEGs_DESeq2_20261215.csv"))[, .(gene, bulk = direction)]
A <- merge(fread(file.path(SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_byCluster_annotated_20261215.csv")), cart_deg_list, by = "gene"); A[, ds := "GSE220243"]
B <- merge(fread(file.path(SC, "GSE255460_clusterLoc_donorPB_DEGs_byCluster_20261215.csv")), cart_deg_list, by = "gene"); B[, ds := "GSE255460"]
nm <- list(GSE220243 = c("0"="InflamC","1"="EC","2"="FC","3"="HomC","4"="RepC","5"="HomC-high","7"="HTC"),
           GSE255460 = c("0"="HomC-like","1"="chondrocyte unresolved","4"="InflamC-like","7"="HTC"))
X <- rbind(A[, .(ds, cluster, gene, logFC, P = adj.P.Val_tissue, bulk)], B[, .(ds, cluster, gene, logFC, P = adj.P.Val_tissue, bulk)])
X[, sig := P < 0.05][, cons := sign(logFC) == ifelse(bulk=="up", 1, -1)]
exp <- list(GSE220243 = c(tests = 6337, sig = 1842, genes = 660, cons = 1803, cgenes = 633), GSE255460 = c(tests = 4264, sig = 481, genes = 280, cons = 470, cgenes = 271))
for (d in names(exp)) { x <- X[ds == d]
  CHK("Fig3-7", paste(d, "tests/sig/genes/consistent/consistent genes"), paste(nrow(x), sum(x$sig), uniqueN(x[sig==TRUE, gene]), sum(x$sig & x$cons), uniqueN(x[sig & cons, gene]), sep = "/"), paste(exp[[d]], collapse = "/")) }
cnt <- X[sig == TRUE, .(up = sum(logFC > 0), down = sum(logFC < 0)), by = .(ds, cluster)][order(ds, cluster)]
CHK("Fig3-7","GSE220243 per-cluster up/down", paste(cnt[ds=="GSE220243", sprintf("%d:%d/%d", cluster, up, down)], collapse=","), "0:145/124,1:134/134,2:200/184,3:149/155,4:208/149,5:65/63,7:65/67")
CHK("Fig3-7","GSE255460 per-cluster up/down", paste(cnt[ds=="GSE255460", sprintf("%d:%d/%d", cluster, up, down)], collapse=","), "0:103/75,1:73/21,4:44/46,7:79/40")
ncl <- c(GSE220243 = 7L, GSE255460 = 4L)
allc <- X[, .(n = .N, ok = all(sig & cons)), by = .(ds, gene, bulk)][ok == TRUE & n == ncl[ds]]
CHK("Fig3-7","genes sig+consistent in all tested clusters (220243/255460)", paste(allc[ds=="GSE220243", .N], allc[ds=="GSE255460", .N], sep = "/"), "28/29")
both <- intersect(X[ds=="GSE220243" & sig & cons, gene], X[ds=="GSE255460" & sig & cons, gene])
CHK("Fig3-7","genes in both datasets (up/down)", sprintf("%d (%d/%d)", length(both), cart_deg_list[gene %in% both & bulk=="up", .N], cart_deg_list[gene %in% both & bulk=="down", .N]), "174 (130/44)")
rep <- list(GSE220243 = c("PFKFB3","HK2","COL11A1","OGN"), GSE255460 = c("PDK4","BTG2","COL1A2","COL3A1"))
for (d in names(rep)) CHK("Fig3-7", paste(d, "representative genes all-cluster sig+consistent"), all(rep[[d]] %in% allc[ds==d, gene]), TRUE)
## A: diverging bar chart
cl <- cnt[order(ds, cluster), .(ds, cluster, up, down)]; cl[, lab := sprintf("C%d %s", cluster, unlist(Map(function(a, b) nm[[a]][as.character(b)], ds, cluster)))]
cl[, tot := up + down]
cll <- melt(cl, id.vars = c("ds","cluster","lab","tot"), measure.vars = c("up","down"), variable.name = "dir", value.name = "n")
cll[, x := ifelse(dir == "up", n, -n)][, lab := factor(paste(ds, lab, sep = "|"), levels = rev(unique(paste(cl$ds, cl$lab, sep = "|"))))]
pA <- ggplot(cll, aes(x, lab, fill = dir)) + geom_col(width = 0.66, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0, colour = PAL$axis, linewidth = 0.3) +
  geom_text(aes(label = n, hjust = ifelse(dir == "up", -0.15, 1.15)), size = 2, family = FONT, colour = PAL$text) +
  facet_grid(ds ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(up = PAL$up, down = PAL$down), labels = c(up = "Higher in OA", down = "Lower in OA"), name = NULL) +
  scale_x_continuous(labels = function(v) abs(v), expand = expansion(mult = 0.16)) + scale_y_discrete(labels = function(x) sub("^.*\\|", "", x)) +
  labs(x = "Tests with BH-adjusted P < 0.05 (DEGs)", y = NULL, title = "Significant pseudobulk tests per cluster") +
  theme_vivid(7.2) + theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0))
## B/C: donor-level logCPM (TMM per cluster, prior.count = 1)
lc <- function(d, genes) {
  pb <- readRDS(file.path(R, "04_processed", if (d == "GSE220243") "GSE220243_clusterLoc_v2_donorCluster_PB_20261215.rds" else "GSE255460_clusterLoc_donorCluster_PB_20261215.rds"))
  me <- as.data.table(pb$meta); me[, cluster := as.character(cluster)]
  rbindlist(lapply(names(nm[[d]]), function(k) { cols <- me[cluster == k, col]; dge <- DGEList(pb$counts[, cols, drop = FALSE]); dge <- calcNormFactors(dge)
    m <- cpm(dge, log = TRUE, prior.count = 1)[genes, , drop = FALSE]
    as.data.table(as.table(m))[, .(gene = V1, col = V2, logCPM = N)][me[cluster == k], on = "col"] }))
}
pd <- function(d) {
  x <- lc(d, rep[[d]]); x[, lab := factor(sprintf("C%s", cluster), levels = sprintf("C%s", names(nm[[d]])))][, gene := factor(gene, levels = rep[[d]])]
  x[, group := factor(group, levels = c("Control","OA"))]
  sm <- x[, .(med = median(logCPM)), by = .(gene, lab, group)]
  ggplot(x, aes(lab, logCPM, fill = group)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.72, seed = 4), shape = 21, colour = "white", stroke = 0.2, size = 1.5, alpha = 0.9) +
    geom_crossbar(data = sm, aes(y = med, ymin = med, ymax = med, colour = group), position = position_dodge(0.72), width = 0.55, linewidth = 0.35, fill = NA) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(Control = PAL$down_l, OA = PAL$teal), name = "Donor group") + scale_colour_manual(values = c(Control = PAL$down, OA = "#1F6B60"), guide = "none") +
    labs(x = NULL, y = "Donor-level log-CPM", title = sprintf("%s: representative DEGs (one dot per donor; bar = median)", d)) +
    theme_vivid(7) + theme(strip.text = element_text(face = "bold.italic"), panel.grid.major.x = element_blank(), legend.position = "right")
}
pB <- pd("GSE220243"); pC <- pd("GSE255460")
p <- pA + (pB / pC + plot_layout(guides = "collect")) + plot_layout(widths = c(0.62, 1.6)) + plot_annotation(tag_levels = list(letters[7:9]), theme = theme(plot.tag = element_text(face = "bold", size = 13, colour = PAL$text)))
save_panel(p, "panel_Fig3_7_scRNA_cluster_tests_donor_expression", 270, 135)
