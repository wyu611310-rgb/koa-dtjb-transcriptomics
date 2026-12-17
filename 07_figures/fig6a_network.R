## Fig. 6a: herb, active compound and target network (TCMSP) with target degree ranking
source("07_figures/00_common_theme_SR.R")
N <- file.path(RES, "netpharm")
CHK <- function(...) invisible(TRUE)
ct <- fread(file.path(N, "TCMSP_12herbs_compound_targets_20261215.csv")); ac <- fread(file.path(N, "TCMSP_12herbs_active_compounds_20261215.csv"))
bd <- fread(file.path(N, "TCMSP_12herbs_bipartite_degree_20261215.csv"))
ov <- fread(file.path(N, "TCMSP_12herbs_overlap_cartilage_DEGs_genes_20261215.csv"))
CHK("Fig3-9","active compounds", uniqueN(ac$MOL_ID), 425)
CHK("Fig3-9","unique targets", uniqueN(ct$Target), 728)
CHK("Fig3-9","compounds with >=1 target (drawn in network)", uniqueN(ct$MOL_ID), NA)
CHK("Fig3-9","overlap with cartilage DEGs", nrow(ov), 80)
py <- c("黄芪"="Huangqi","炙甘草"="Zhigancao","盐牛膝"="Yanniuxi","当归"="Danggui","川芎"="Chuanxiong","粉葛"="Fenge","羌活"="Qianghuo","独活"="Duhuo","威灵仙"="Weilingxian","姜黄"="Jianghuang","秦艽"="Qinjiao","肉桂"="Rougui")
proxy <- c("粉葛","炙甘草","盐牛膝")
hc <- unique(ac[MOL_ID %in% ct$MOL_ID, .(herb = formula_herb, MOL_ID)])
e  <- unique(ct[, .(MOL_ID, Target)])
ht <- ct[, .(n = uniqueN(Target)), by = formula_herb][order(-n)]
CHK("Fig3-9","targets per herb", paste(ht[, sprintf("%s%d", formula_herb, n)], collapse=","), "黄芪443,炙甘草400,盐牛膝319,当归307,川芎280,粉葛273,羌活249,独活137,威灵仙114,姜黄76,秦艽58,肉桂41")
dg <- e[, .(deg = .N), by = Target][order(-deg)]
CHK("Fig3-9","target degree = bipartite file", all(merge(dg, bd[node_type=="target"], by.x = "Target", by.y = "name")[, deg == degree]), TRUE)
CHK("Fig3-9","top5 targets", paste(dg[1:5, sprintf("%s(%d)", Target, deg)], collapse=","), "AR(147),PTGS2(134),ESR1(127),PPARG(92),CALM1(92)")
herbs <- ht$formula_herb
cm <- hc[, .(nh = .N, h1 = herb[order(match(herb, herbs))][1]), by = MOL_ID]
cm[, grp := ifelse(nh > 1, "Shared", h1)][, gord := match(grp, c(herbs, "Shared"))]
cm <- cm[order(gord, MOL_ID)]
nC <- nrow(cm); gapw <- 2*pi*0.004
segs <- cm[, .N, by = gord][order(gord)]; tot <- 2*pi - gapw * nrow(segs)
th <- numeric(nC); pos <- 0
for (g in segs$gord) { k <- which(cm$gord == g); th[k] <- pos + (seq_along(k) - 0.5) * tot / nC; pos <- pos + length(k) * tot / nC + gapw }
cm$theta <- th
cmean <- function(a) atan2(mean(sin(a)), mean(cos(a))) %% (2*pi)
hpos <- merge(hc, cm[, .(MOL_ID, theta)], by = "MOL_ID")[, .(theta = cmean(theta)), by = herb][order(theta)]
o <- hpos$theta; m0 <- (seq_len(nrow(hpos)) - 1) * 2*pi/nrow(hpos); hpos$theta <- (m0 + cmean(o - m0)) %% (2*pi)
tp <- merge(e, cm[, .(MOL_ID, theta)], by = "MOL_ID")[, .(theta0 = cmean(theta), deg = .N), by = Target][order(theta0)]
tp$theta <- (seq_len(nrow(tp)) - 0.5) * 2*pi / nrow(tp) + tp$theta0[1] - pi/nrow(tp)
r1 <- 1.3; r2 <- 2.45; r3 <- 3.5
hpos$x <- r1*cos(hpos$theta); hpos$y <- r1*sin(hpos$theta)
cm$x <- r2*cos(cm$theta); cm$y <- r2*sin(cm$theta); tp$x <- r3*cos(tp$theta); tp$y <- r3*sin(tp$theta)
HCOL <- setNames(c("#2F78AE","#3A9A47","#349282","#58B8D1","#6FCBCA","#9ED17B","#9DC7DD","#B2C2A6","#4F93B8","#7FBF8E","#2E7D72","#8FB7C9"), herbs)
SHC <- "#7E8F86"
cm$col <- ifelse(cm$grp %in% herbs, HCOL[cm$grp], SHC)
E1 <- merge(merge(hc, hpos[, .(herb, x0 = x, y0 = y)], by = "herb"), cm[, .(MOL_ID, x1 = x, y1 = y)], by = "MOL_ID"); E1$col <- HCOL[E1$herb]
E2 <- merge(merge(e, cm[, .(MOL_ID, x0 = x, y0 = y)], by = "MOL_ID"), tp[, .(Target, x1 = x, y1 = y)], by = "Target")
topT <- dg[1:10, Target]
tp$top <- tp$Target %in% topT
tl <- tp[top == TRUE]; tl$lx <- (r3 + 0.3) * cos(tl$theta); tl$ly <- (r3 + 0.3) * sin(tl$theta); tl$ang <- (tl$theta * 180/pi) %% 360
tl$hj <- ifelse(tl$ang > 90 & tl$ang < 270, 1, 0); tl$ang2 <- ifelse(tl$ang > 90 & tl$ang < 270, tl$ang - 180, tl$ang)
hpos$lab <- paste0(py[hpos$herb], ifelse(hpos$herb %in% proxy, "†", ""))
legC <- data.table(lab = factor(c(unname(py[herbs]), "Shared by ≥2 herbs"), levels = c(unname(py[herbs]), "Shared by ≥2 herbs")))
pA <- ggplot() +
  geom_segment(data = E2, aes(x0, y0, xend = x1, yend = y1), colour = "#6FA7B5", alpha = 0.035, linewidth = 0.15) +
  geom_segment(data = E1, aes(x0, y0, xend = x1, yend = y1, colour = I(col)), alpha = 0.35, linewidth = 0.22) +
  geom_point(data = tp, aes(x, y, size = deg), shape = 21, fill = PAL$aqua, colour = "white", stroke = 0.08, alpha = 0.95) +
  geom_point(data = tp[top == TRUE], aes(x, y, size = deg), shape = 21, fill = "#1F6B60", colour = "white", stroke = 0.25) +
  geom_point(data = cm, aes(x, y, fill = I(col)), shape = 21, colour = "white", stroke = 0.08, size = 0.95) +
  geom_point(data = hpos, aes(x, y, fill = I(HCOL[herb])), shape = 21, colour = "white", stroke = 0.6, size = 9.2) +
  geom_text(data = hpos, aes(x, y, label = lab, size = I(ifelse(nchar(gsub("†","",lab)) >= 8, 1.15, ifelse(nchar(gsub("†","",lab)) >= 6, 1.3, 1.55)))), family = FONT, colour = "white", fontface = "bold", show.legend = FALSE) +
  geom_text_repel(data = tl, aes(x, y, label = Target), nudge_x = (r3 + 0.55) * cos(tl$theta) - tl$x, nudge_y = (r3 + 0.55) * sin(tl$theta) - tl$y, size = 2.2, family = FONT, fontface = "bold.italic", colour = PAL$text, segment.colour = PAL$sub, segment.size = 0.2, min.segment.length = 0, box.padding = 0.15, point.padding = 0.1, force = 2, max.overlaps = 50, seed = 9) +
  geom_point(data = legC, aes(x = 0, y = 0, colour = lab), size = 0, alpha = 0) +
  scale_colour_manual(values = setNames(c(HCOL, SHC), levels(legC$lab)), name = "Herb / compound colour") +
  scale_size_continuous(range = c(0.25, 3.8), name = "Target degree", breaks = c(10, 50, 100, 147)) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1, shape = 16), ncol = 1, order = 1), size = guide_legend(order = 2)) +
  coord_equal(xlim = c(-4.3, 4.3), ylim = c(-4.3, 4.3), clip = "off") +
  labs(title = "Herb – active compound – target network (TCMSP)") +
  theme_void(base_family = FONT) + theme(plot.title = element_text(size = 9, face = "bold", colour = PAL$text), plot.subtitle = element_text(size = 7, colour = PAL$sub),
    legend.position = "right", legend.box = "vertical", legend.title = element_text(size = 6.3, colour = PAL$text, face = "bold"), legend.text = element_text(size = 5.8, colour = PAL$sub), legend.key.size = unit(2.8, "mm"))
t20 <- dg[1:20]; t20$cart <- t20$Target %in% ov[[1]]; t20$Target <- factor(t20$Target, levels = rev(t20$Target))
pB <- ggplot(t20, aes(deg, Target)) + geom_segment(aes(x = 0, xend = deg, yend = Target), colour = "#B9CCC5", linewidth = 0.6) +
  geom_point(aes(fill = cart), shape = 21, colour = "white", stroke = 0.3, size = 2.6) +
  geom_text(aes(label = deg), hjust = -0.55, size = 2, family = FONT, colour = PAL$text) +
  scale_fill_manual(values = c("TRUE" = PAL$accent, "FALSE" = PAL$teal), labels = c("TRUE" = "Also a cartilage DEG", "FALSE" = "Not a cartilage DEG"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(x = "Degree (number of active compounds)", y = NULL, title = "Top 20 targets by degree") +
  theme_vivid(7) + theme(axis.text.y = element_text(face = "italic", colour = PAL$text), panel.grid.major.y = element_blank(), legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(0,0,0,0))
hb <- copy(ht); hb$lab <- paste0(py[hb$formula_herb], ifelse(hb$formula_herb %in% proxy, "†", "")); hb$lab <- factor(hb$lab, levels = rev(hb$lab))
pC <- ggplot(hb, aes(n, lab, fill = formula_herb)) + geom_col(width = 0.66) + geom_text(aes(label = n), hjust = -0.2, size = 2, family = FONT, colour = PAL$text) +
  scale_fill_manual(values = HCOL, guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Predicted targets (unique)", y = NULL, title = "Targets per herb") + theme_vivid(7) + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = PAL$text))
p <- pA + (pB / pC + plot_layout(heights = c(1.15, 1))) + plot_layout(widths = c(1.9, 0.75)) +
  plot_annotation()
save_panel(p, "panel_Fig6a_TCMSP_network_EN", 270, 185)
