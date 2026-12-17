## Fig. 3d-f: Hallmark, PROGENy and shared transcription-factor activity in the four synovial cohorts
source("07_figures/00_common_theme_SR.R")
CHK <- function(...) invisible(TRUE)
CO <- c("GSE55457","GSE55235","GSE206848","GSE82107"); ROLE <- c(GSE55457 = "Discovery", GSE55235 = "Discovery", GSE206848 = "Replication", GSE82107 = "Replication")
rd <- function(ds, kind) { f <- switch(kind, H = "%s_GSVA_Hallmark_GSVA_limma.csv", P = "%s_PROGENy_PROGENy_decoupleR_ulm_limma.csv", T = "%s_CollecTRI_CollecTRI_decoupleR_ulm_limma.csv")
  d <- fread(file.path(RES, "pathway", sprintf(f, ds))); setnames(d, intersect(c("pathway","TF"), names(d)), "term"); d[, cohort := ds]; d }
H <- rbindlist(lapply(CO, rd, "H")); P <- rbindlist(lapply(CO, rd, "P")); T <- rbindlist(lapply(CO, rd, "T"))
for (k in list(list(H,"Hallmark","3/20/3/0"), list(P,"PROGENy","2/8/0/0"), list(T,"CollecTRI","44/317/6/2")))
  CHK("Fig3-5", paste(k[[2]], "sig per cohort"), paste(sapply(CO, function(c) k[[1]][cohort==c & adj.P.Val<0.05, .N]), collapse="/"), k[[3]])
shared <- function(D) { a <- D[cohort=="GSE55457" & adj.P.Val<0.05]; b <- D[cohort=="GSE55235" & adj.P.Val<0.05]; m <- merge(a[,.(term,x=logFC)], b[,.(term,y=logFC)], by="term"); m[sign(x)==sign(y), term] }
hS <- shared(H); pS <- shared(P); tS <- shared(T)
CHK("Fig3-5","Hallmark shared", paste(sort(hm_label(hS)), collapse=","), NA)
CHK("Fig3-5","PROGENy shared", paste(sort(pS), collapse=","), "MAPK,VEGF")
CHK("Fig3-5","TF shared n", length(tS), 33)
tw <- dcast(T[term %in% tS], term ~ cohort, value.var = "logFC")
CHK("Fig3-5","TF same dir GSE206848/GSE82107/both", sprintf("%d/%d/%d", sum(sign(tw$GSE206848)==sign(tw$GSE55457)), sum(sign(tw$GSE82107)==sign(tw$GSE55457)), sum(sign(tw$GSE206848)==sign(tw$GSE55457) & sign(tw$GSE82107)==sign(tw$GSE55457))), "27/10/7")
both7 <- tw[sign(GSE206848)==sign(GSE55457) & sign(GSE82107)==sign(GSE55457), term]
CHK("Fig3-5","TF same dir in both", paste(sort(both7), collapse=","), "ARNT,ATF5,HLX,LMX1B,NFIB,TLX1,VEZF1")
hRows <- unique(H[adj.P.Val < 0.05, term])   # Hallmark pathways with FDR < 0.05 in any synovial cohort
CHK("Fig3-5","Hallmark rows shown (sig in any cohort)", length(hRows), NA)
heat4 <- function(D, terms, title, lab = identity, mark = NULL, ysize = 6.3) {
  d <- D[term %in% terms]; ordt <- d[cohort %in% c("GSE55457","GSE55235"), .(m = mean(logFC)), by = term][order(m), term]
  d[, term := factor(term, levels = ordt)][, cohort := factor(cohort, levels = CO)][, role := factor(ROLE[as.character(cohort)], levels = c("Discovery","Replication"))]
  L <- quantile(abs(d$logFC), 0.98)
  ylab <- function(x) { y <- lab(x); if (!is.null(mark)) y <- ifelse(x %in% mark, paste0(y, " \u2020"), y); y }
  ggplot(d, aes(cohort, term, fill = pmax(pmin(logFC, L), -L))) + geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = star(adj.P.Val), colour = I(star_col(pmax(pmin(logFC, L), -L), L))), size = 2.3, vjust = 0.75, family = FONT) +
    facet_grid(. ~ role, scales = "free_x", space = "free_x") +
    scale_fill_gradientn(colours = DIV, limits = c(-L, L), name = "logFC") + scale_y_discrete(labels = ylab) + scale_x_discrete(position = "bottom") +
    labs(x = NULL, y = NULL, title = title) + theme_heat(7.2) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.2), axis.text.y = element_text(size = ysize, colour = PAL$text),
          legend.key.width = unit(2.3, "mm"), legend.key.height = unit(6, "mm"), panel.spacing.x = unit(1.2, "mm"), strip.text = element_text(size = 6.5))
}
pA <- heat4(H, hRows, "Hallmark GSVA\n(FDR < 0.05 in at least\none cohort)", hm_label, mark = hS)
pB <- heat4(P, unique(P$term), "PROGENy\n(14 pathways)\n", prog_label, mark = pS)
pC <- heat4(T, tS, "CollecTRI\n(33 TFs shared by the\ndiscovery cohorts)", mark = both7, ysize = 5.8)
p <- (pA | pB | pC) + plot_layout(widths = c(1, 1, 1)) +
  plot_annotation(tag_levels = list(letters[4:6]), theme = theme(plot.tag = element_text(face = "bold", size = 13, colour = PAL$text)))
save_panel(p, "panel_Fig3_5_synovium_pathway_TF_activity", 230, 150)
