## SR panels: GSE117999 direction check, network proximity z, proxy-herb sensitivity
source("07_figures/00_common_theme_SR.R")

## ---- Panel: cartilage replication-check direction (for Fig.2d) ----
rep <- fread(file.path(RES, "cartilage/cartilage_replication_GSE117999_from_DESeq2_20261215.csv"))
rep <- rep[!is.na(logFC_rep) & !is.na(dir_rep)]
tab <- rep[, .N, by = .(dir_disc, direction_replicated)]
n_det <- nrow(rep)
n_agree <- sum(rep$direction_replicated)
pct <- round(100 * n_agree / n_det, 1)
## scatter of logFC discovery vs check for detected DEGs
rep[, agree := fifelse(direction_replicated, "Same direction", "Opposite")]
set.seed(1)
lab <- rbind(
  rep[direction_replicated == TRUE][order(-abs(logFC_disc))][1:8],
  rep[direction_replicated == FALSE][order(-abs(logFC_disc))][1:4]
)
p_rep <- ggplot(rep, aes(logFC_disc, logFC_rep)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = PAL$mintbg, alpha = 0.55) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = PAL$icebg, alpha = 0.7) +
  geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = PAL$axis, linewidth = 0.3) +
  geom_point(aes(fill = agree), shape = 21, colour = "white", stroke = 0.12, size = 1.35, alpha = 0.8) +
  geom_label_repel(data = lab, aes(label = gene), family = FONT, fontface = "italic", size = 2.2,
                   colour = PAL$text, fill = alpha("white", 0.9), label.size = 0.12,
                   segment.colour = PAL$sub, segment.size = 0.2, max.overlaps = 40, seed = 1) +
  scale_fill_manual(values = c("Same direction" = PAL$teal, "Opposite" = PAL$ns)) +
  labs(x = expression(log[2]~"FC, GSE114007 (discovery)"),
       y = expression(log[2]~"FC, GSE117999 (check)"),
       title = "Cartilage DEGs in the check cohort",
       fill = NULL) +
  theme_vivid(8) + theme(legend.position = "top", legend.justification = "left", panel.grid.major = element_blank())
save_panel(p_rep, "panel_Fig2d_cartilage_check_direction", 95, 85)
cat("agree", n_agree, "of", n_det, pct, "%
")

## ---- Panel: network proximity z (Fig.6b) ----
prox <- fread(file.path(RES, "netpharm/network_proximity_STRING_results_20261215.csv"))
prox[, set_lab := fcase(
  label == "cartilage_up", "Cartilage up",
  label == "cartilage_down", "Cartilage down",
  label == "synovium_up", "Synovium up",
  label == "synovium_down", "Synovium down"
)]
prox[, mode_lab := fifelse(remove_overlap, "Overlap removed", "Overlap kept")]
prox[, set_lab := factor(set_lab, levels = c("Cartilage up", "Cartilage down", "Synovium up", "Synovium down"))]
prox[, mode_lab := factor(mode_lab, levels = c("Overlap kept", "Overlap removed"))]
prox[, sig := p_empirical < 0.05]
p_z <- ggplot(prox, aes(set_lab, z, fill = mode_lab)) +
  geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.35) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("z = %.2f
P = %.3f", z, p_empirical),
                y = z + ifelse(z >= 0, 0.35, -0.35)),
            position = position_dodge(width = 0.72), size = 2.15, colour = PAL$text, family = FONT, lineheight = 0.95) +
  scale_fill_manual(values = c("Overlap kept" = PAL$teal, "Overlap removed" = PAL$aqua)) +
  labs(x = NULL, y = "Network proximity z", title = "Network proximity to formula targets", fill = NULL) +
  theme_vivid(8) + theme(legend.position = "top", legend.justification = "left",
                         axis.text.x = element_text(size = 7.5, colour = PAL$text),
                         panel.grid.major.x = element_blank())
save_panel(p_z, "panel_Fig6b_network_proximity_z", 140, 90)

## ---- Panel: proxy-herb sensitivity (Fig.6c) ----
px <- fread(file.path(RES, "netpharm/network_proximity_proxyDrop_comparison_vs_full12_20261215.csv"))
## Focus on cartilage_up, overlap kept (main positive result)
sub <- px[label == "cartilage_up" & remove_overlap == FALSE]
sub[, scenario_lab := fcase(
  scenario == "drop_fenge_gegen", "Drop Gegen proxy",
  scenario == "drop_zhigancao_gancao", "Drop Gancao proxy",
  scenario == "drop_yanniuxi_niuxi", "Drop Niuxi proxy",
  scenario == "drop_all3_proxies", "Drop all three proxies",
  default = scenario
)]
## Add full12 baseline from prox
base <- prox[label == "cartilage_up" & remove_overlap == FALSE, .(scenario_lab = "Full 12 herbs", z = z, p_empirical = p_empirical, direction_consistent = TRUE)]
sub2 <- rbind(
  base,
  sub[, .(scenario_lab, z, p_empirical, direction_consistent)],
  fill = TRUE
)
sub2[, scenario_lab := factor(scenario_lab, levels = c("Full 12 herbs", "Drop Gegen proxy", "Drop Gancao proxy", "Drop Niuxi proxy", "Drop all three proxies"))]
p_px <- ggplot(sub2, aes(scenario_lab, z, fill = scenario_lab == "Full 12 herbs")) +
  geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.35) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("z = %.2f
P = %.3f", z, p_empirical), y = z / 2),
            size = 2.2, colour = "white", family = FONT, fontface = "bold", lineheight = 0.95) +
  scale_fill_manual(values = c("TRUE" = PAL$deep, "FALSE" = PAL$teal), guide = "none") +
  labs(x = NULL, y = "Proximity z (cartilage up, overlap kept)",
       title = "Proxy-herb removal sensitivity") +
  theme_vivid(8) + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 6.8, colour = PAL$text),
                         panel.grid.major.x = element_blank())
save_panel(p_px, "panel_Fig6c_proxy_herb_sensitivity", 120, 85)
cat("new panels done
")
