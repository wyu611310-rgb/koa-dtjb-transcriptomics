## Fig. 3a-c: Hallmark, PROGENy and CollecTRI activity in cartilage cohorts
source("07_figures/00_common_theme_SR.R")
CHK <- function(...) invisible(TRUE)
rd <- function(ds, kind) { f <- switch(kind, H = "%s_GSVA_Hallmark_GSVA_limma.csv", P = "%s_PROGENy_PROGENy_decoupleR_ulm_limma.csv", T = "%s_CollecTRI_CollecTRI_decoupleR_ulm_limma.csv")
  d <- fread(file.path(RES, "pathway", sprintf(f, ds))); setnames(d, intersect(c("pathway","TF"), names(d)), "term"); d[, cohort := ds]; d }
H <- rbind(rd("GSE114007","H"), rd("GSE117999","H")); P <- rbind(rd("GSE114007","P"), rd("GSE117999","P")); T <- rbind(rd("GSE114007","T"), rd("GSE117999","T"))
hs <- H[cohort=="GSE114007" & adj.P.Val < 0.05]
CHK("Fig3-4","GSE114007 Hallmark sig (up/down)", sprintf("%d (%d/%d)", nrow(hs), sum(hs$logFC>0), sum(hs$logFC<0)), "15 (6/9)")
ps <- P[cohort=="GSE114007" & adj.P.Val < 0.05]
CHK("Fig3-4","GSE114007 PROGENy sig", paste(ps[order(-logFC), sprintf("%s %.3f", term, logFC)], collapse="; "), NA)
CHK("Fig3-4","GSE114007 PROGENy sig n", nrow(ps), 5)
ts <- T[cohort=="GSE114007" & adj.P.Val < 0.05]
CHK("Fig3-4","CollecTRI TFs / sig / up / down", sprintf("%d/%d/%d/%d", T[cohort=="GSE114007", .N], nrow(ts), sum(ts$logFC>0), sum(ts$logFC<0)), "630/329/137/192")
CHK("Fig3-4","GSE117999 any sig (H/P/T)", sprintf("%d/%d/%d", H[cohort=="GSE117999" & adj.P.Val<0.05,.N], P[cohort=="GSE117999" & adj.P.Val<0.05,.N], T[cohort=="GSE117999" & adj.P.Val<0.05,.N]), "0/0/0")
w <- function(D, terms) { x <- dcast(D[term %in% terms], term ~ cohort, value.var = "logFC"); x }
hw <- w(H, hs$term); CHK("Fig3-4","Hallmark same direction in GSE117999", sum(sign(hw$GSE114007) == sign(hw$GSE117999)), 8)
pw <- w(P, ps$term); CHK("Fig3-4","PROGENy same direction", paste(sort(pw[sign(GSE114007)==sign(GSE117999), term]), collapse=","), "Hypoxia,WNT")
tw <- merge(ts[, .(term, a = logFC)], T[cohort=="GSE117999", .(term, b = logFC)], by = "term")
CHK("Fig3-4","TF same direction in GSE117999", sum(sign(tw$a) == sign(tw$b)), 181)
heat <- function(D, terms, title, lab = identity, lim = NULL) {
  d <- D[term %in% terms]; ordt <- d[cohort=="GSE114007"][order(logFC), term]
  d[, term := factor(term, levels = ordt)][, cohort := factor(cohort, levels = c("GSE114007","GSE117999"))]
  L <- if (is.null(lim)) max(abs(d$logFC)) else lim
  ggplot(d, aes(cohort, term, fill = logFC)) + geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = star(adj.P.Val), colour = I(star_col(logFC, L))), size = 2.6, vjust = 0.75, family = FONT) +
    scale_fill_gradientn(colours = DIV, limits = c(-L, L), name = "logFC") +
    scale_y_discrete(labels = lab) + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = title) + theme_heat(7.5) +
    theme(legend.key.width = unit(2.4, "mm"), legend.key.height = unit(7, "mm"), axis.text.x = element_text(size = 6.2, angle = 35, hjust = 0, colour = PAL$text))
}
pA <- heat(H, hs$term, "Hallmark GSVA
(15 pathways, FDR < 0.05
in GSE114007)", hm_label)
pB <- heat(P, unique(P$term), "PROGENy
(14 pathways)", prog_label)
tw[, conc := ifelse(sign(a) == sign(b), "Same direction", "Opposite direction")]
lim <- max(abs(c(tw$a, tw$b))) * 1.03
lab <- tw[order(-abs(a))][1:10]
pC <- ggplot(tw, aes(a, b)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = PAL$mintbg) + annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = PAL$icebg) +
  geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.25) + geom_vline(xintercept = 0, colour = PAL$axis, linewidth = 0.25) +
  geom_point(aes(fill = conc), shape = 21, colour = "white", stroke = 0.15, size = 1.5, alpha = 0.9) +
  geom_text_repel(data = lab, aes(label = term), size = 2.1, family = FONT, colour = PAL$text, segment.size = 0.2, segment.colour = PAL$sub, max.overlaps = 30, seed = 3) +
  annotate("label", x = max(abs(tw$a)) * 1.02, y = -max(abs(tw$b)) * 1.05, hjust = 1, vjust = 0, size = 2.2, family = FONT, colour = PAL$text, fill = "white",
           label = sprintf("Same direction: %d / %d", sum(tw$conc=="Same direction"), nrow(tw))) +
  scale_fill_manual(values = c("Same direction" = PAL$teal, "Opposite direction" = PAL$sage), name = NULL) +
  coord_cartesian(xlim = c(-max(abs(tw$a)), max(abs(tw$a))) * 1.04, ylim = c(-max(abs(tw$b)), max(abs(tw$b))) * 1.08) +
  labs(x = "TF activity logFC, GSE114007", y = "TF activity logFC, GSE117999", title = "329 differential CollecTRI TFs
in GSE114007, direction in GSE117999") +
  theme_vivid(7.5) + theme(legend.position = "top", legend.justification = "left", panel.grid.major = element_blank(), plot.title = element_text(size = 8))
p <- (pA | (pB / plot_spacer() + plot_layout(heights = c(1, 0.05))) | pC) + plot_layout(widths = c(0.5, 0.42, 1.3)) +
  plot_annotation(tag_levels = list(letters[1:3]), theme = theme(plot.tag = element_text(face = "bold", size = 13, colour = PAL$text)))
save_panel(p, "panel_Fig3_4_cartilage_pathway_TF_activity", 240, 120)
