## Docking figures
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(scales)})
source("config/config.R")
RES <- file.path(ROOT, "05_results/netpharm_stage4_20261216")
DOCK <- file.path(RES, "docking")
FIG <- file.path(ROOT, "06_figures/netpharm_stage4_20261216")
for (s in c("pdf","png")) dir.create(file.path(FIG, s), recursive=TRUE, showWarnings=FALSE)
FONT <- "Noto Sans CJK SC"
PAL <- list(up="#3A9A47", down="#2F78AE", teal="#349282", aqua="#58B8D1", mint="#6FCBCA",
            sage="#B2C2A6", mintbg="#E9F7E5", text="#24363A", sub="#56645F", grid="#E7EFEA", axis="#7C8984", ns="#C8D0CB")
SEQ <- c("#F7FEF0", "#BFE8C1", "#6FCBCA", "#349282", "#1F6B60")
theme_vivid <- function(base = 8) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(colour = PAL$axis, linewidth = 0.35),
          axis.ticks = element_line(colour = PAL$axis, linewidth = 0.3),
          axis.text = element_text(colour = PAL$sub, size = base - 0.5),
          axis.title = element_text(colour = PAL$text, size = base + 0.5),
          panel.grid.major = element_line(colour = PAL$grid, linewidth = 0.25),
          legend.background = element_blank(),
          legend.title = element_text(size = base - 0.5, colour = PAL$text, face = "bold"),
          legend.text = element_text(size = base - 1, colour = PAL$sub),
          plot.title = element_text(size = base + 1, face = "bold", colour = PAL$text, hjust = 0),
          plot.subtitle = element_blank(),
          strip.background = element_rect(fill = PAL$mintbg, colour = NA),
          strip.text = element_text(face = "bold", colour = PAL$text, size = base - 0.5),
          plot.margin = margin(4, 6, 4, 4))
}
save_both <- function(p, name, w, h) {
  ggsave(file.path(FIG, "pdf", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG, "png", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
  cat("saved", name, "\n")
}

dock <- fread(file.path(DOCK, "docking_results_20261216.csv"))
dock <- dock[status == "ok"]
dock[, aff := as.numeric(affinity_kcal_mol)]
dock[, label := paste0(name, " (", MOL_ID, ")")]
# heatmap
dock[, gene := factor(gene, levels = c("PTGS2", "PPARG", "DPP4"))]
p1 <- ggplot(dock, aes(gene, reorder(name, aff), fill = aff)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", aff)), size = 2.2, colour = PAL$text, family = FONT) +
  scale_fill_gradientn(colours = rev(SEQ), name = "Affinity\n(kcal/mol)") +
  labs(x = "Target (redock-validated)", y = NULL,
       title = "Compound-target docking affinities") +
  theme_vivid(8) + theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())
save_both(p1, "FigNP6_docking_affinity_heatmap", 110, 95)

p1e <- ggplot(dock, aes(gene, reorder(name, aff), fill = aff)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", aff)), size = 2.2, colour = PAL$text) +
  scale_fill_gradientn(colours = rev(SEQ), name = "Affinity\n(kcal/mol)") +
  labs(x = "Target (redock-validated)", y = NULL,
       title = "Compound–target docking affinities") +
  theme_vivid(8) + theme(text = element_text(family = "DejaVu Sans"),
                         panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())
save_both(p1e, "FigNP6_docking_affinity_heatmap_EN", 110, 95)

# redock summary bars
rd <- fread(file.path(DOCK, "redock_validation_20261216.csv"))
rd[, rmsd_n := as.numeric(rmsd)]
rd[, status_cn := fcase(
  status == "pass", "Pass (RMSD <= 2 A)",
  status == "rmsd_fail", "Fail (RMSD > 2 A)",
  default = status
)]
p2 <- ggplot(rd[!is.na(rmsd_n)], aes(gene, rmsd_n, fill = status == "pass")) +
  geom_col(width = 0.62, colour = NA) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = PAL$axis, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", rmsd_n)), vjust = -0.35, size = 2.4, colour = PAL$text, family = FONT) +
  scale_fill_manual(values = c("TRUE" = PAL$up, "FALSE" = PAL$ns), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(x = NULL, y = "Co-crystal redock RMSD (A)",
       title = "Co-crystal ligand redocking validation") +
  theme_vivid(8)
save_both(p2, "FigNP7_redock_RMSD_validation", 95, 70)

p2e <- ggplot(rd[!is.na(rmsd_n)], aes(gene, rmsd_n, fill = status == "pass")) +
  geom_col(width = 0.62, colour = NA) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = PAL$axis, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", rmsd_n)), vjust = -0.35, size = 2.4, colour = PAL$text) +
  scale_fill_manual(values = c("TRUE" = PAL$up, "FALSE" = PAL$ns), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(x = NULL, y = "Co-crystal redock RMSD (Å)",
       title = "Co-crystal ligand redocking validation") +
  theme_vivid(8) + theme(text = element_text(family = "DejaVu Sans"))
save_both(p2e, "FigNP7_redock_RMSD_validation_EN", 95, 70)

cat("DOCK_FIGS_DONE\n")
