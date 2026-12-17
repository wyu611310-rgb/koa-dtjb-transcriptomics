## 24_scrna_synovium_figures.R
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork); library(ggrepel); library(scales)})
source("config/config.R"); TAG <- "20261217"
RES <- file.path(ROOT, "05_results/scrna_synovium_20261217"); PROC <- file.path(ROOT, "04_processed/scrna_synovium_20261217")
FIG <- file.path(ROOT, "06_figures/scrna_synovium_20261217")
for (s in c("pdf","png")) dir.create(file.path(FIG, s), FALSE, TRUE)
FONT <- "Noto Sans CJK SC"
PAL <- list(up="#3A9A47", down="#2F78AE", up_l="#9ED17B", down_l="#9DC7DD", teal="#349282", mintbg="#E9F7E5",
            text="#24363A", sub="#56645F", grid="#E7EFEA", axis="#7C8984")
DIV <- c("#2F78AE", "#9DC7DD", "#F7FBF4", "#9ED17B", "#3A9A47")
SEQ <- c("#F7FEF0", "#BFE8C1", "#6FCBCA", "#349282", "#1F6B60")
POP <- c("Lining fibroblasts","Sublining fibroblasts","Macrophages","Dendritic cells","T/NK cells","B/plasma cells",
         "Endothelial cells","Mural cells","Mast cells","Proliferating cells")
POPCN <- setNames(POP, POP)  # English labels used for all versions
POPCOL <- setNames(c("#3A9A47","#9ED17B","#2F78AE","#58B8D1","#349282","#9DC7DD","#6FCBCA","#B2C2A6","#1F6B60","#7E9C8A"), POP)
theme_v <- function(base=8) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(colour=PAL$axis, linewidth=0.35), axis.ticks=element_line(colour=PAL$axis, linewidth=0.3),
        axis.text=element_text(colour=PAL$sub, size=base-0.5), axis.title=element_text(colour=PAL$text, size=base+0.5),
        legend.key.size=unit(3.2,"mm"), legend.title=element_text(size=base-0.5, colour=PAL$text, face="bold"),
        legend.text=element_text(size=base-1, colour=PAL$sub), strip.background=element_rect(fill=PAL$mintbg, colour=NA),
        strip.text=element_text(face="bold", colour=PAL$text, size=base-0.5), plot.margin=margin(4,6,4,4))
save_both <- function(p, name, w, h) {
  ggsave(file.path(FIG, "pdf", paste0(name, ".pdf")), p, width=w, height=h, units="mm", device=cairo_pdf)
  ggsave(file.path(FIG, "png", paste0(name, ".png")), p, width=w, height=h, units="mm", dpi=300, device=ragg::agg_png, bg="white")
  cat("saved", name, "\n") }
TXT <- list(
  en=list(umap1="UMAP 1", umap2="UMAP 2", pop="Cell population", det="Detection fraction", expr="Scaled expression",
          up="Up-regulated DEGs", down="Down-regulated DEGs", z="Row Z score", cons="Donors", mod="Module score", modup="Up-regulated DEG module", moddn="Down-regulated DEG module"),
  cn=list(umap1="UMAP 1", umap2="UMAP 2", pop="Cell population", det="Detection fraction", expr="Scaled expression",
          up="Up-regulated DEGs", down="Down-regulated DEGs", z="Row Z score", cons="Donors", mod="Module score", modup="Up-regulated DEG module", moddn="Down-regulated DEG module"))
plab <- function(x, L) if (L=="cn") unname(POPCN[x]) else x

for (DS in c("GSE248453","GSE152805")) {
  um <- fread(file.path(PROC, paste0(DS, "_synovium_umap_coords_", TAG, ".csv")))
  dot <- fread(file.path(RES, paste0(DS, "_synovium_population_marker_dot_", TAG, ".csv")))
  gp <- fread(file.path(RES, paste0(DS, "_synovium_DEG55_perGene_perPopulation_stats_", TAG, ".csv")))
  cons <- fread(file.path(RES, paste0(DS, "_synovium_DEG55_donor_consistency_", TAG, ".csv")))
  msd <- fread(file.path(RES, paste0(DS, "_synovium_DEGset_moduleScore_donorPopulation_", TAG, ".csv")))
  pops <- intersect(POP, unique(um$population)); nd <- uniqueN(um$donor)
  for (L in c("cn","en")) {
    T <- TXT[[L]]; sfx <- paste0("_", toupper(L), "_", TAG)
    # 1 UMAP
    u <- copy(um); u[, lab := plab(population, L)]; u[, lab := factor(lab, levels=plab(pops, L))]
    cen <- u[, .(UMAP1=median(UMAP1), UMAP2=median(UMAP2), n=.N), by=lab]
    cen[, txt := sprintf("%s\n(n = %s)", lab, format(n, big.mark=",", trim=TRUE))]
    cols <- setNames(POPCOL[pops], plab(pops, L))
    p1 <- ggplot(u, aes(UMAP1, UMAP2, colour=lab)) + geom_point(size=0.35, alpha=0.75, stroke=0) +
      geom_label_repel(data=cen, aes(label=txt), size=2.1, family=FONT, colour=PAL$text, fill=alpha("white",0.85), label.size=0.15,
                       box.padding=0.4, seed=20261215, min.segment.length=0, segment.size=0.25, segment.colour=PAL$sub, lineheight=0.9) +
      scale_colour_manual(values=cols, guide="none") + guides(colour="none") + labs(x=T$umap1, y=T$umap2) + theme_v() + coord_fixed()
    save_both(p1, paste0(DS, "_synovium_UMAP_population", sfx), 120, 110)
    # 2 marker dot
    d <- copy(dot)[population %in% pops]; d[, z := (mean_expr - mean(mean_expr))/sd(mean_expr), by=gene]
    d[, lab := factor(plab(population, L), levels=rev(plab(pops, L)))]; d[, gene := factor(gene, levels=unique(dot$gene))]
    p2 <- ggplot(d, aes(gene, lab)) + geom_point(aes(size=det_frac, fill=z), shape=21, colour="#9FB3AA", stroke=0.15) +
      scale_size_area(max_size=4.2, name=T$det, breaks=c(0.25,0.5,0.75)) +
      scale_fill_gradientn(colours=SEQ, name=T$expr) + labs(x=NULL, y=NULL) + theme_v() +
      theme(axis.text.x=element_text(angle=45, hjust=1, face="italic"), panel.grid.major=element_line(colour=PAL$grid, linewidth=0.2))
    save_both(p2, paste0(DS, "_synovium_marker_dotplot", sfx), 150, 80)
    # 3 heatmap of donor-mean pseudobulk logCPM (row z)
    rk <- setdiff(pops, "Proliferating cells")
    h <- gp[population %in% rk & !is.na(donor_mean_logCPM)]
    h[, z := (donor_mean_logCPM - mean(donor_mean_logCPM))/sd(donor_mean_logCPM), by=gene]
    co <- copy(cons); co[, top_i := match(top_population_PB, rk)]; setorder(co, direction, top_i, -n_donors_top_rank_same, -margin_top_vs_second_logCPM)
    co[, dirlab := factor(ifelse(direction=="up", T$up, T$down), levels=c(T$up, T$down))]
    h <- merge(h, co[, .(gene, dirlab, top_population_PB)], by="gene")
    h[, gene := factor(gene, levels=rev(co$gene))]; h[, lab := factor(plab(population, L), levels=plab(rk, L))]
    h[, is_top := population == top_population_PB]
    zl <- max(abs(h$z), na.rm=TRUE)
    ph <- ggplot(h, aes(lab, gene)) + geom_tile(aes(fill=z), colour="white", linewidth=0.3) +
      geom_point(data=h[is_top==TRUE], shape=16, size=0.9, colour=PAL$text) +
      scale_fill_gradientn(colours=DIV, limits=c(-zl, zl), name=T$z) +
      facet_grid(dirlab ~ ., scales="free_y", space="free_y") + labs(x=NULL, y=NULL) + theme_v() +
      theme(axis.line=element_blank(), axis.ticks=element_blank(), axis.text.x=element_text(angle=45, hjust=1),
            axis.text.y=element_text(face="italic", size=6), strip.text.y=element_text(angle=270))
    cc <- copy(co); cc[, gene := factor(gene, levels=rev(co$gene))]; cc[, x := T$cons]
    pc <- ggplot(cc, aes(x, gene)) + geom_tile(aes(fill=n_donors_top_rank_same), colour="white", linewidth=0.3) +
      geom_text(aes(label=sprintf("%d/%d", n_donors_top_rank_same, nd)), size=1.9, family=FONT,
                colour=ifelse(cc$n_donors_top_rank_same >= 0.6*nd, "white", PAL$text)) +
      scale_fill_gradientn(colours=SEQ, limits=c(0, nd), name=T$cons, breaks=seq(0, nd, by=ifelse(nd>4,2,1))) +
      facet_grid(dirlab ~ ., scales="free_y", space="free_y") + labs(x=NULL, y=NULL) + theme_v() +
      theme(axis.line=element_blank(), axis.ticks=element_blank(), axis.text.y=element_blank(), axis.text.x=element_text(angle=45, hjust=1),
            strip.text.y=element_blank(), strip.background=element_blank())
    p3 <- ph + pc + plot_layout(widths=c(length(rk), 1.1), guides="collect")
    save_both(p3, paste0(DS, "_synovium_DEG55_donorPB_heatmap", sfx), 150, 200)
    # 4 module scores, donor-level points
    m <- melt(msd[population %in% pops], id.vars=c("donor","population","n_cells"), measure.vars=c("up_module","down_module"))
    m[, set := factor(ifelse(variable=="up_module", T$modup, T$moddn), levels=c(T$modup, T$moddn))]
    ordp <- m[variable=="up_module", .(md=median(value)), by=population][order(-md), population]
    m[, lab := factor(plab(population, L), levels=plab(intersect(ordp, pops), L))]
    p4 <- ggplot(m, aes(lab, value)) + geom_hline(yintercept=0, colour=PAL$axis, linewidth=0.25, linetype="22") +
      geom_boxplot(aes(fill=set), width=0.6, outlier.shape=NA, linewidth=0.3, colour=PAL$sub, alpha=0.55) +
      geom_point(aes(colour=set), position=position_jitter(width=0.12, seed=20261215), size=1.1, alpha=0.9) +
      scale_fill_manual(values=setNames(c(PAL$up_l, PAL$down_l), c(T$modup, T$moddn)), guide="none") +
      scale_colour_manual(values=setNames(c(PAL$up, PAL$down), c(T$modup, T$moddn)), guide="none") +
      facet_wrap(~set, ncol=1, scales="free_y") + labs(x=NULL, y=T$mod) + theme_v() +
      theme(axis.text.x=element_text(angle=45, hjust=1), panel.grid.major.y=element_line(colour=PAL$grid, linewidth=0.2))
    save_both(p4, paste0(DS, "_synovium_DEGset_moduleScore_donor", sfx), 130, 130)
  }
}
