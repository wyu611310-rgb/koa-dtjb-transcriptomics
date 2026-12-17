## SR English figure theme — blue-green palette
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork); library(ggrepel); library(scales)})
source("config/config.R")
R   <- ROOT
RES <- file.path(R, "05_results")
FIG_SRC <- file.path(R, "06_figures/chapter3_results")
OUT <- FIG_ROOT
dir.create(file.path(OUT, "panels"), FALSE, TRUE)
dir.create(file.path(OUT, "pdf"), FALSE, TRUE)
dir.create(OUT, FALSE, TRUE)
FONT <- "Noto Sans CJK SC"
PAL <- list(
  up = "#3A9A47", down = "#2F78AE", up_l = "#9ED17B", down_l = "#9DC7DD",
  teal = "#349282", aqua = "#58B8D1", mint = "#6FCBCA", sage = "#B2C2A6",
  mintbg = "#E9F7E5", icebg = "#EAF8FD", accent = "#D4579B", ns = "#C8D0CB",
  text = "#24363A", sub = "#56645F", grid = "#E7EFEA", axis = "#7C8984")
DIV  <- c("#2F78AE", "#9DC7DD", "#F7FBF4", "#9ED17B", "#3A9A47")
SEQ  <- c("#F7FEF0", "#BFE8C1", "#6FCBCA", "#349282", "#1F6B60")
CLU  <- c("#2F78AE","#3A9A47","#58B8D1","#9ED17B","#349282","#9DC7DD","#6FCBCA","#B2C2A6","#7E9C8A","#D4579B")
theme_vivid <- function(base = 8) {
  theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(colour = PAL$axis, linewidth = 0.35),
        axis.ticks = element_line(colour = PAL$axis, linewidth = 0.3),
        axis.text = element_text(colour = PAL$sub, size = base - 0.5),
        axis.title = element_text(colour = PAL$text, size = base + 0.5),
        panel.grid.major = element_line(colour = PAL$grid, linewidth = 0.25),
        legend.key.size = unit(3.2, "mm"), legend.background = element_blank(),
        legend.title = element_text(size = base - 0.5, colour = PAL$text, face = "bold"),
        legend.text = element_text(size = base - 1, colour = PAL$sub),
        plot.title = element_text(size = base + 1, face = "bold", colour = PAL$text, hjust = 0),
        plot.subtitle = element_text(size = base - 0.5, colour = PAL$sub, hjust = 0),
        plot.tag = element_text(size = base + 4, face = "bold", colour = PAL$text),
        plot.caption = element_blank(),
        strip.background = element_rect(fill = PAL$mintbg, colour = NA),
        strip.text = element_text(face = "bold", colour = PAL$text, size = base - 0.5),
        plot.margin = margin(4, 6, 4, 4))
}
theme_heat <- function(base = 8) theme_vivid(base) + theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
save_panel <- function(p, name, w, h) {
  ggsave(file.path(OUT, "pdf", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUT, "panels", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
  cat("saved", name, "
")
}
hm_label <- function(x) { x <- sub("^HALLMARK_", "", x); x <- gsub("_", " ", x); x <- tolower(x)
  x <- paste0(toupper(substr(x,1,1)), substring(x,2))
  rep <- c("tnfa"="TNF-α","nfkb"="NF-κB","il2"="IL-2","stat5"="STAT5","il6"="IL-6","jak"="JAK","stat3"="STAT3","kras"="KRAS","mtorc1"="mTORC1","myc"="MYC","e2f"="E2F","g2m"="G2M","dna"="DNA","uv"="UV","pi3k"="PI3K","akt"="AKT","mtor"="mTOR","tgf beta"="TGF-β","wnt"="WNT","p53"="p53","notch"="Notch","Tnfa"="TNF-α","Il2"="IL-2","Il6"="IL-6","Kras"="KRAS","Mtorc1"="mTORC1","Myc"="MYC","E2f"="E2F","G2m"="G2M","Dna"="DNA","Uv"="UV","Pi3k"="PI3K","Tgf beta"="TGF-β","Wnt"="WNT","Notch"="Notch","Epithelial mesenchymal transition"="EMT","Reactive oxygen species pathway"="ROS pathway","Interferon"="IFN","interferon"="IFN")
  for (k in names(rep)) x <- gsub(paste0("\\b",k,"\\b"), rep[[k]], x, perl = TRUE); x }
star <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
prog_label <- function(x) { m <- c(TGFb = "TGF-β", NFkB = "NF-κB", TNFa = "TNF-α"); ifelse(x %in% names(m), m[x], x) }
star_col <- function(v, L) ifelse(abs(v) > 0.45 * L, "white", "#24363A")
