## Fig. 4j-m: pseudobulk PROGENy and Hallmark activity by cluster in both cartilage scRNA datasets
source("07_figures/00_common_theme_SR.R")
CHK <- function(...) invisible(TRUE)
SC <- file.path(RES, "scrna")
nm <- list(GSE220243 = c("0"="InflamC","1"="EC","2"="FC","3"="HomC","4"="RepC","5"="HomC-high","7"="HTC"),
           GSE255460 = c("0"="HomC-like","1"="chondrocyte unresolved","4"="InflamC-like","7"="HTC"))
rd <- function(d, k) { x <- fread(file.path(SC, sprintf(if (k == "P") "%s_PB_PROGENy_ulm_limma_byCluster_20261215.csv" else "%s_PB_GSVA_Hallmark_limma_byCluster_20261215.csv", d)))
  setnames(x, intersect(c("source","pathway"), names(x)), "term"); x[, ds := d]; x }
P <- rbind(rd("GSE220243","P"), rd("GSE255460","P")); H <- rbind(rd("GSE220243","H"), rd("GSE255460","H"))
CHK("Fig3-8","PROGENy tests/sig GSE220243", sprintf("%d/%d", P[ds=="GSE220243",.N], P[ds=="GSE220243" & adj.P.Val_tissue<0.05,.N]), "98/15")
CHK("Fig3-8","Hallmark tests/sig GSE220243", sprintf("%d/%d", H[ds=="GSE220243",.N], H[ds=="GSE220243" & adj.P.Val_tissue<0.05,.N]), "350/8")
CHK("Fig3-8","PROGENy tests/sig GSE255460", sprintf("%d/%d", P[ds=="GSE255460",.N], P[ds=="GSE255460" & adj.P.Val_tissue<0.05,.N]), "56/1")
CHK("Fig3-8","Hallmark tests/sig GSE255460", sprintf("%d/%d", H[ds=="GSE255460",.N], H[ds=="GSE255460" & adj.P.Val_tissue<0.05,.N]), "200/0")
hy <- P[ds=="GSE220243" & term=="Hypoxia" & adj.P.Val_tissue<0.05]
CHK("Fig3-8","Hypoxia down clusters / logFC range", sprintf("%s / %.3f..%.3f", paste(sort(hy$cluster), collapse=","), min(hy$logFC), max(hy$logFC)), "0,1,2,3,4,5,7 / -3.200..-1.121")
CHK("Fig3-8","GSE220243 C5 NFkB/TNFa logFC", sprintf("%.3f/%.3f", P[ds=="GSE220243" & cluster==5 & term=="NFkB", logFC], P[ds=="GSE220243" & cluster==5 & term=="TNFa", logFC]), "3.435/2.944")
CHK("Fig3-8","GSE255460 C7 TGFb logFC/adjP", sprintf("%.3f/%.3f", P[ds=="GSE255460" & cluster==7 & term=="TGFb", logFC], P[ds=="GSE255460" & cluster==7 & term=="TGFb", adj.P.Val_tissue]), "1.525/0.031")
hsig <- H[adj.P.Val_tissue < 0.05]; CHK("Fig3-8","Hallmark sig (cluster:pathway)", paste(hsig[order(cluster), sprintf("C%d:%s", cluster, hm_label(term))], collapse="; "), NA)
hRows <- unique(hsig$term)
mk <- function(D, d, terms, lab, title, ttl_x = TRUE) {
  x <- D[ds == d & term %in% terms]; x[, cl := factor(sprintf("C%d %s", cluster, nm[[d]][as.character(cluster)]), levels = sprintf("C%s %s", names(nm[[d]]), nm[[d]]))]
  ordt <- D[term %in% terms, .(m = mean(logFC)), by = term][order(m), term]; x[, term := factor(term, levels = ordt)]
  L <- max(abs(D[term %in% terms, logFC]))
  ggplot(x, aes(cl, term, fill = logFC)) + geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = star(adj.P.Val_tissue), colour = I(star_col(logFC, L))), size = 2.5, vjust = 0.75, family = FONT) +
    scale_fill_gradientn(colours = DIV, limits = c(-L, L), name = "logFC") + scale_y_discrete(labels = lab) +
    labs(x = NULL, y = NULL, title = title) + theme_heat(7.2) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.2, colour = PAL$text), axis.text.y = element_text(size = 6.4, colour = PAL$text),
          legend.key.width = unit(2.3, "mm"), legend.key.height = unit(6, "mm"))
}
pA <- mk(P, "GSE220243", unique(P$term), prog_label, "GSE220243 PROGENy")
pB <- mk(P, "GSE255460", unique(P$term), prog_label, "GSE255460 PROGENy")
pC <- mk(H, "GSE220243", hRows, hm_label, "GSE220243 Hallmark")
pD <- mk(H, "GSE255460", hRows, hm_label, "GSE255460 Hallmark")
p <- ((pA | pB) + plot_layout(widths = c(7, 4.6), guides = "collect")) / ((pC | pD) + plot_layout(widths = c(7, 4.6), guides = "collect")) + plot_layout(heights = c(14, 5.5)) +
  plot_annotation(tag_levels = list(letters[10:13]), theme = theme(plot.tag = element_text(face = "bold", size = 13, colour = PAL$text)))
save_panel(p, "panel_Fig3_8_scRNA_pseudobulk_PROGENy_Hallmark", 200, 165)
