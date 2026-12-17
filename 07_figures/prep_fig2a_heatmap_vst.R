## Fig. 2a heatmap matrix: VST recomputed from raw counts (same filter and design as 06_deseq2_gse114007.R), for visualization only
suppressPackageStartupMessages({library(DESeq2); library(limma)})
source("config/config.R")
R <- ROOT
dir.create(file.path(R,"06_figures/chapter3_results/intermediate"), recursive=TRUE, showWarnings=FALSE)
obj <- readRDS(file.path(R,"04_processed/GSE114007_counts_pheno.rds"))
counts <- obj$counts; ph <- as.data.frame(obj$pheno)
ph$group <- factor(ph$group, levels=c("Control","OA")); ph$platform <- factor(ph$platform)
stopifnot(identical(colnames(counts), ph$sample))
min_n <- min(table(ph$group)); keep <- rowSums(counts >= 10) >= min_n
cts <- counts[keep,]; cat("genes after filter:", nrow(cts), "\n")
rownames(ph) <- ph$sample
dds <- DESeqDataSetFromMatrix(cts, ph, ~ platform + group)
vsd <- vst(dds, blind=TRUE); m <- assay(vsd)
## Remove platform effect for display only (group kept), consistent with the main model ~ platform + group
m2 <- removeBatchEffect(m, batch=ph$platform, design=model.matrix(~group, ph))
cart_deg_list <- read.csv(file.path(R,"05_results/cartilage/cartilage_DEGs_DESeq2_20261215.csv"))
cat("DEGs:", nrow(cart_deg_list), " present:", sum(cart_deg_list$gene %in% rownames(m2)), "\n")
z <- t(scale(t(m2[cart_deg_list$gene,])))
write.csv(z, file.path(R,"06_figures/chapter3_results/intermediate/GSE114007_DEG1453_vst_platformRemoved_z.csv"))
write.csv(ph[,c("sample","group","platform","age","sex")], file.path(R,"06_figures/chapter3_results/intermediate/GSE114007_sample_annot.csv"), row.names=FALSE)
