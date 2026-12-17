## Fig. 2a-c panels.
source("07_figures/00_common_theme_SR.R")
INT <- file.path(FIG_SRC, "intermediate")
SC  <- file.path(RES, "scrna")
N   <- file.path(RES, "netpharm")

## Fig2a volcano
deg <- fread(file.path(RES, "cartilage/GSE114007_DESeq2_main_platform_group_DEG_full.csv"))
deg[, sig := fifelse(adj.P.Val < 0.05 & logFC >= 1, "Up", fifelse(adj.P.Val < 0.05 & logFC <= -1, "Down", "NS"))]
deg[, y := -log10(adj.P.Val)]
lab <- rbind(deg[sig=="Down"][order(adj.P.Val)][1:8], deg[sig=="Up"][order(adj.P.Val)][1:6])
pA <- ggplot(deg, aes(logFC, y)) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#F2F5F3") +
  annotate("rect", xmin = 1, xmax = Inf, ymin = -log10(0.05), ymax = Inf, fill = PAL$mintbg, alpha = 0.7) +
  annotate("rect", xmin = -Inf, xmax = -1, ymin = -log10(0.05), ymax = Inf, fill = PAL$icebg, alpha = 0.9) +
  geom_point(data = deg[sig=="NS"], colour = PAL$ns, size = 0.55, alpha = 0.55, stroke = 0) +
  geom_point(data = deg[sig!="NS"], aes(fill = sig), shape = 21, colour = "white", stroke = 0.12, size = 1.25, alpha = 0.85) +
  geom_hline(yintercept = -log10(0.05), linetype = "22", colour = PAL$axis, linewidth = 0.3) +
  geom_vline(xintercept = c(-1, 1), linetype = "22", colour = PAL$axis, linewidth = 0.3) +
  geom_label_repel(data = lab, aes(label = gene), family = FONT, fontface = "italic", size = 2.3, colour = PAL$text,
                   fill = alpha("white", 0.88), label.size = 0.15, label.r = unit(0.12, "lines"), label.padding = unit(0.12, "lines"),
                   segment.colour = PAL$sub, segment.size = 0.25, min.segment.length = 0, box.padding = 0.35, max.overlaps = 50, seed = 1) +
  scale_fill_manual(values = c(Up = PAL$up, Down = PAL$down), name = NULL,
                    labels = c(Up = sprintf("Up in OA (n = %d)", sum(deg$sig=="Up")),
                               Down = sprintf("Down in OA (n = %d)", sum(deg$sig=="Down")))) +
  labs(x = expression(log[2]~"fold change (OA vs control)"), y = expression(-log[10]~"BH-adjusted"~italic(P)),
       title = "GSE114007 cartilage DEGs") +
  theme_vivid(8) + theme(legend.position = "top", legend.justification = "left", panel.grid.major = element_blank())
save_panel(pA, "panel_Fig2a_cartilage_volcano", 100, 90)

## Heatmap
z  <- fread(file.path(INT, "GSE114007_DEG1453_vst_platformRemoved_z.csv"))
an <- fread(file.path(INT, "GSE114007_sample_annot.csv"))
cart_deg_list <- fread(file.path(RES, "cartilage/cartilage_DEGs_DESeq2_20261215.csv"))
genes <- cart_deg_list$gene
mat <- as.matrix(z[, -1, with = FALSE]); rownames(mat) <- z[[1]]
mat <- mat[intersect(genes, rownames(mat)), an$sample]
dir <- setNames(cart_deg_list$direction, cart_deg_list$gene)
upg <- rownames(mat)[dir[rownames(mat)] == "up"]
dng <- rownames(mat)[dir[rownames(mat)] == "down"]
ord_up <- upg[order(rowMeans(mat[upg, an$group == "OA", drop = FALSE]) - rowMeans(mat[upg, an$group == "Control", drop = FALSE]), decreasing = TRUE)]
ord_dn <- dng[order(rowMeans(mat[dng, an$group == "OA", drop = FALSE]) - rowMeans(mat[dng, an$group == "Control", drop = FALSE]), decreasing = FALSE)]
ord <- c(ord_up, ord_dn)
if (length(ord) > 400) {
  set.seed(1)
  ord <- c(ord_up[round(seq(1, length(ord_up), length.out = 200))],
           ord_dn[round(seq(1, length(ord_dn), length.out = 200))])
}
ml <- melt(as.data.table(mat[ord, , drop = FALSE], keep.rownames = "gene"), id.vars = "gene", variable.name = "sample", value.name = "z")
ml[, gene := factor(gene, levels = rev(ord))]
ml[, sample := factor(as.character(sample), levels = an$sample)]
pH <- ggplot(ml, aes(sample, gene, fill = z)) +
  geom_raster() +
  scale_fill_gradientn(colours = DIV, limits = c(-2, 2), oob = squish, name = "Row z") +
  labs(x = sprintf("Samples (control n = %d, OA n = %d)", sum(an$group=="Control"), sum(an$group=="OA")),
       y = NULL, title = "Cartilage DEGs (expression heatmap)") +
  theme_heat(7) + theme(axis.text = element_blank(), axis.title.x = element_text(size = 7, colour = PAL$sub),
                        legend.key.height = unit(4, "mm"))
save_panel(pH, "panel_Fig2a_cartilage_heatmap", 90, 90)

## Fig2b synovium scatter
a <- fread(file.path(RES, "synovium/GSE55457_main_DEG_full.csv"))[, .(gene, logFC_a = logFC, FDR_a = adj.P.Val)]
b <- fread(file.path(RES, "synovium/GSE55235_main_DEG_full.csv"))[, .(gene, logFC_b = logFC, FDR_b = adj.P.Val)]
m <- merge(a, b, by = "gene")
syn_deg_list <- fread(file.path(RES, "synovium/synovium_DEGs_20261215.csv"))
m[, deg := "NS"]
m[gene %in% syn_deg_list[direction == "up", gene], deg := "Up"]
m[gene %in% syn_deg_list[direction == "down", gene], deg := "Down"]
m[, one := (FDR_a < 0.05 & abs(logFC_a) >= 1) | (FDR_b < 0.05 & abs(logFC_b) >= 1)]
lab2 <- rbind(m[deg == "Up"][order(-(abs(logFC_a)+abs(logFC_b)))][1:7],
              m[deg == "Down"][order(-(abs(logFC_a)+abs(logFC_b)))][1:12])
pB <- ggplot(m, aes(logFC_a, logFC_b)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = PAL$mintbg, alpha = 0.5) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = PAL$icebg, alpha = 0.65) +
  geom_point(data = m[deg == "NS" & one == TRUE], colour = "#B9CCC5", size = 0.9, alpha = 0.7) +
  geom_point(data = m[deg == "NS" & one == FALSE], colour = PAL$ns, size = 0.45, alpha = 0.4) +
  geom_point(data = m[deg != "NS"], aes(fill = deg), shape = 21, colour = "white", stroke = 0.15, size = 1.8, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = PAL$axis, linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = PAL$axis, linewidth = 0.25) +
  geom_label_repel(data = lab2, aes(label = gene), family = FONT, fontface = "italic", size = 2.15, colour = PAL$text,
                   fill = alpha("white", 0.9), label.size = 0.12, segment.colour = PAL$sub, segment.size = 0.2, max.overlaps = 40, seed = 2) +
  scale_fill_manual(values = c(Up = PAL$up, Down = PAL$down), name = NULL,
                    labels = c(Up = "Up in OA (n = 16)", Down = "Down in OA (n = 39)")) +
  labs(x = expression(log[2]~"FC, GSE55457"), y = expression(log[2]~"FC, GSE55235"),
       title = "Synovium discovery cohorts") +
  theme_vivid(8) + theme(legend.position = "top", legend.justification = "left", panel.grid.major = element_blank())
save_panel(pB, "panel_Fig2b_synovium_discovery_scatter", 100, 90)

## Fig2c pooled forest summary
mt <- fread(file.path(RES, "synovium/synovium_metafor_REML_DEGs_20261215.csv"))
cat("meta cols:", paste(names(mt), collapse=","), "
")
fdr_col <- if ("adj.P.Val" %in% names(mt)) "adj.P.Val" else if ("p_BH" %in% names(mt)) "p_BH" else if ("FDR" %in% names(mt)) "FDR" else if ("padj" %in% names(mt)) "padj" else NA
yi_col <- if ("beta" %in% names(mt)) "beta" else if ("yi" %in% names(mt)) "yi" else if ("TE" %in% names(mt)) "TE" else if ("logFC_pooled" %in% names(mt)) "logFC_pooled" else NA
ci_l <- if ("CI.L" %in% names(mt)) "CI.L" else if ("ci.lb" %in% names(mt)) "ci.lb" else NA
ci_r <- if ("CI.R" %in% names(mt)) "CI.R" else if ("ci.ub" %in% names(mt)) "ci.ub" else NA
stopifnot(!is.na(fdr_col), !is.na(yi_col), !is.na(ci_l), !is.na(ci_r))
ms <- mt[get(fdr_col) < 0.05]
setorderv(ms, fdr_col)
ms[, gene_f := factor(gene, levels = rev(gene[order(get(yi_col))]))]
pC <- ggplot(ms, aes(.data[[yi_col]], gene_f)) +
  geom_vline(xintercept = 0, colour = PAL$axis, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = .data[[ci_l]], xmax = .data[[ci_r]]), height = 0.25, colour = PAL$teal, linewidth = 0.45) +
  geom_point(aes(fill = .data[[yi_col]] > 0), shape = 23, size = 2.4, colour = "white", stroke = 0.3) +
  scale_fill_manual(values = c("TRUE" = PAL$up, "FALSE" = PAL$down), guide = "none") +
  labs(x = expression(log[2]~"FC pooled (OA vs control), 95% CI"), y = NULL,
       title = "Synovium random-effects pooling") +
  theme_vivid(8) + theme(panel.grid.major.y = element_blank())
save_panel(pC, "panel_Fig2c_synovium_REML_pooled", 110, max(70, 12 + 4.2 * nrow(ms)))
cat("Fig. 2a-c panels done; forest n=", nrow(ms), "
")
