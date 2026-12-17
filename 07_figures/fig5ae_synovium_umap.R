## Fig.5 panels a and e: synovial UMAP population maps with labels kept inside the canvas
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(ggrepel); library(scales)})
source("07_figures/00_common_theme_SR.R")
TAG <- "20261217"
PROC <- file.path(ROOT, "04_processed/scrna_synovium_20261217")
POP <- c("Lining fibroblasts","Sublining fibroblasts","Macrophages","Dendritic cells","T/NK cells","B/plasma cells",
         "Endothelial cells","Mural cells","Mast cells","Proliferating cells")
POPCOL <- setNames(c("#3A9A47","#9ED17B","#2F78AE","#58B8D1","#349282","#9DC7DD","#6FCBCA","#B2C2A6","#1F6B60","#7E9C8A"), POP)
for (DS in c("GSE248453","GSE152805")) {
  um <- fread(file.path(PROC, paste0(DS, "_synovium_umap_coords_", TAG, ".csv")))
  pops <- intersect(POP, unique(um$population))
  u <- copy(um)
  if (!"population" %in% names(u)) stop("no population column: ", paste(names(u), collapse=","))
  u[, lab := factor(population, levels = pops)]
  cols <- POPCOL[pops]
  cen <- u[, .(UMAP1=median(UMAP1), UMAP2=median(UMAP2), n=.N), by=lab]
  cen[, txt := sprintf("%s\n(n = %s)", lab, format(n, big.mark=","))]
  xr <- range(u$UMAP1); yr <- range(u$UMAP2)
  p1 <- ggplot(u, aes(UMAP1, UMAP2, colour=lab)) + geom_point(size=0.35, alpha=0.75, stroke=0) +
    geom_label_repel(data=cen, aes(label=txt), size=2.1, family=FONT, colour=PAL$text, fill=alpha("white",0.85), label.size=0.15,
                     box.padding=0.4, seed=20261215, min.segment.length=0, segment.size=0.25, segment.colour=PAL$sub, lineheight=0.9,
                     max.overlaps = Inf) +
    scale_colour_manual(values=cols, guide="none") + guides(colour="none") + labs(x="UMAP 1", y="UMAP 2") +
    theme_vivid(8) + theme(panel.grid.major=element_blank(), plot.margin=margin(6,8,4,4)) +
    coord_fixed(clip = "off",
                xlim = c(xr[1] - 0.08*diff(xr), xr[2] + 0.08*diff(xr)),
                ylim = c(yr[1] - 0.08*diff(yr), yr[2] + 0.14*diff(yr)))
  save_panel(p1, paste0("panel_", DS, "_synovium_UMAP_population_EN"), 120, 110)
}
