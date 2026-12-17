## Cartilage scRNA overview panels for Fig. 4
source("07_figures/00_common_theme_SR.R")
INT <- file.path(FIG_SRC, "intermediate")
SC  <- file.path(RES, "scrna")

cfg <- list(
  GSE220243 = list(
    meta = "GSE220243_clusterLoc_v2_donorCluster_PB_meta_annotated_20261215.csv",
    ann = "GSE220243_cluster_celltype_annotation_20261215.csv",
    name = c("InflamC","EC","FC","HomC","RepC","HomC-high","Ctrl-CHI3L1-high","HTC")),
  GSE255460 = list(
    meta = "GSE255460_clusterLoc_donorCluster_PB_meta_20261215.csv",
    ann = "GSE255460_cluster_celltype_annotation_20261215.csv",
    name = c("HomC-like","chondrocyte unresolved","RepC-like","PRG4-related unresolved",
             "InflamC-like","FC","EC-like","HTC","vascular or osteo","myeloid markers"))
)

rows <- list()
for (ds in names(cfg)) {
  cf <- cfg[[ds]]; nk <- length(cf$name); labs_cl <- sprintf("C%d %s", 0:(nk-1), cf$name)
  me <- fread(file.path(SC, cf$meta)); me[, cluster := as.integer(cluster)]
  um <- fread(file.path(INT, paste0(ds, "_ref_umap_coords.csv")))
  um[, cl := factor(sprintf("C%s", cluster), levels = sprintf("C%d", 0:(nk-1)))]
  cols <- setNames(CLU[seq_len(nk)], sprintf("C%d", 0:(nk-1)))
  cen <- um[, .(x = median(UMAP1), y = median(UMAP2)), by = cl]
  set.seed(1)
  um_plot <- if (nrow(um) > 25000) um[sample(.N, 25000)] else um
  pU <- ggplot(um_plot, aes(UMAP1, UMAP2, colour = cl)) +
    geom_point(size = 0.28, alpha = 0.55, stroke = 0) +
    geom_label(data = cen, aes(x, y, label = cl), colour = PAL$text, fill = alpha("white", 0.85),
               size = 2.0, family = FONT, fontface = "bold", label.padding = unit(0.08, "lines"),
               linewidth = 0.12, inherit.aes = FALSE) +
    scale_colour_manual(values = cols, guide = "none") + coord_equal() +
    labs(title = ds) +
    theme_vivid(7) + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid.major = element_blank())
  an <- fread(file.path(SC, cf$ann))
  dp <- fread(file.path(INT, paste0(ds, "_ref_dotplot_keymarkers.csv")))
  km <- unique(unlist(lapply(an$key_markers, function(s) head(trimws(strsplit(gsub("\\(.*?\\)", "", s), "[;,]")[[1]]), 3))))
  km <- c(intersect(km, unique(dp$features.plot)),
          setdiff(intersect(c("COL2A1","ACAN","SOX9","PECAM1","PTPRC"), unique(dp$features.plot)), km))
  d <- dp[features.plot %in% km]
  d[, gene := factor(features.plot, levels = km)]
  d[, cl := factor(sprintf("C%s", id), levels = rev(sprintf("C%d", 0:(nk-1))))]
  pD <- ggplot(d, aes(gene, cl)) +
    geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, colour = "#9FB3AA", stroke = 0.15) +
    scale_fill_gradientn(colours = SEQ, name = "Scaled mean") +
    scale_size(range = c(0.2, 3.4), limits = c(0, 100), breaks = c(25, 50, 75, 100), name = "% cells") +
    scale_y_discrete(labels = setNames(labs_cl, sprintf("C%d", 0:(nk-1)))) +
    labs(x = NULL, y = NULL, title = "Marker genes") +
    theme_vivid(6.5) + theme(axis.text.x = element_text(angle = 50, hjust = 1, face = "italic", size = 5.5, colour = PAL$text),
                             axis.text.y = element_text(size = 5.8),
                             panel.grid.major = element_line(colour = "#F0F4F1", linewidth = 0.2),
                             legend.key.size = unit(2.4, "mm"))
  cs <- me[, .(cells = sum(n_cells), ctrl = uniqueN(donor[group=="Control"]), oa = uniqueN(donor[group=="OA"])), by = cluster][order(cluster)]
  cs[, lab := factor(sprintf("C%d %s", cluster, cf$name[cluster + 1]), levels = rev(labs_cl))]
  pBar <- ggplot(cs, aes(cells, lab)) +
    geom_col(fill = PAL$teal, width = 0.7) +
    geom_text(aes(label = sprintf("%s (%d/%d)", format(cells, big.mark=","), ctrl, oa)),
              hjust = -0.05, size = 2.0, colour = PAL$sub, family = FONT) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.42))) +
    labs(x = "Cells in pseudobulk", y = NULL, title = "Cells (Ctrl/OA donors)") +
    theme_vivid(6.5) + theme(panel.grid.major.y = element_blank())
  rows[[ds]] <- pU + pD + pBar + plot_layout(widths = c(1.05, 1.35, 1.0))
}
p6 <- (rows[[1]] / rows[[2]]) + plot_annotation(tag_levels = list(letters[1:6]),
  theme = theme(plot.tag = element_text(face = "bold", size = 12, colour = PAL$text)))
save_panel(p6, "panel_Fig4ab_cartilage_scRNA_overview", 220, 160)
cat("scRNA overview saved\n")
