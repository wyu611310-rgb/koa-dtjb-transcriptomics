## Annotate GSE220243 clusters from markers + key genes; write mapping and remapped PB DE
source("config/config.R")
suppressPackageStartupMessages(library(data.table))
DIR_SC <- file.path(ROOT, "05_results", "scrna")

ann <- data.table(
  cluster = as.character(0:7),
  celltype_en = c(
    "InflamC",
    "EC",
    "FC",
    "HomC",
    "RepC",
    "HomC-high",
    "Ctrl-CHI3L1-high_provisional",
    "HTC"
  ),
  celltype_zh = c(
    "Inflammatory chondrocytes",
    "Effector chondrocytes",
    "Fibrochondrocyte-like cells",
    "Homeostatic chondrocytes",
    "Reparative chondrocytes",
    "High-matrix chondrocytes",
    "Control-enriched CHI3L1-high chondrocytes (provisional)",
    "Hypertrophic chondrocytes"
  ),
  confidence = c("high","high","high","high","high","moderate","low_provisional","high"),
  key_markers = c(
    "PLA2G2A;CHI3L2;CHI3L1;CCL2;SERPINA3;CTHRC1",
    "FST;INHBA;LIF;COL2A1;ACAN;SOX9",
    "COL1A1;COL1A2;PRG4;LUM;IGFBP5;GPNMB",
    "FRZB;CYTL1;SCRG1;ACAN;COMP;DCN;STC2",
    "HTRA1;ASPN;THY1;EFEMP1;FGF18;TGFBI",
    "ACAN;COL2A1;COMP (highest matrix; FindAllMarkers top genes weak)",
    "CHI3L1;LOX;ANGPTL4;SDC4 (OA donors=0)",
    "COL10A1;IBSP;SPP1;RUNX2"
  ),
  rationale_zh = c(
    "PLA2G2A/CHI3L2/CHI3L1/CCL2 high, COL2A1 and ACAN moderate, consistent with inflammatory chondrocytes.",
    "FST/INHBA/LIF are classic effector chondrocyte markers, with high COL2A1/ACAN/SOX9/COMP.",
    "COL1A1/COL1A2 strongly high while COL2A1/ACAN very low, with PRG4/LUM, consistent with fibrochondrocyte-like cells.",
    "FRZB/CYTL1/SCRG1 with high ACAN/COMP/DCN support homeostatic chondrocytes; stress genes FOS/HSPA1A may be present.",
    "HTRA1/ASPN/THY1/EFEMP1/FGF18 high, COL2A1 moderate, COMP/FN1 high, consistent with a reparative profile.",
    "ACAN/COL2A1/COMP highest among clusters, clear cartilage matrix profile; top FindAllMarkers genes are weakly distinctive, so confidence is moderate and no finer subtype name is given.",
    "Found only in control donors (OA=0), CHI3L1/LOX/ANGPTL4 high, COL2A1 low; no one-to-one match to standard OA atlases, so the name stays provisional and cluster 6 is tracked as such.",
    "COL10A1/IBSP/SPP1 strongly high, RUNX2 relatively high, hypertrophic chondrocytes."
  ),
  pecam1_ptprc_note = c(
    "PECAM1/PTPRC nearly absent",
    "PECAM1/PTPRC nearly absent",
    "PECAM1/PTPRC nearly absent; CD68 slightly higher than some chondrocyte subsets but still low",
    "PECAM1/PTPRC nearly absent",
    "PECAM1/PTPRC nearly absent",
    "PECAM1/PTPRC slightly higher than other chondrocyte subsets but still very low, not enough to call it endothelial or immune admixture",
    "PECAM1/PTPRC nearly absent",
    "PECAM1/PTPRC nearly absent"
  )
)
fwrite(ann, file.path(DIR_SC, "GSE220243_cluster_celltype_annotation_20261215.csv"))

contam <- data.table(
  check = c("endothelial_PECAM1_VWF", "immune_PTPRC_CD3D", "dedicated_nonchondrocyte_cluster"),
  result = c(
    "No separate endothelial cluster; PECAM1/VWF very low in all clusters",
    "No separate immune cluster; PTPRC/CD3D very low overall, cluster 5 slightly higher but not enough to change the label",
    "All 8 clusters are dominated by cartilage matrix, hypertrophic, fibrous or inflammatory markers; no endothelial or immune cell type was defined"
  )
)
fwrite(contam, file.path(DIR_SC, "GSE220243_PECAM1_PTPRC_marker_check_20261215.csv"))

writeLines(c(
  "GSE220243 cluster annotation 2026-12-15",
  "Basis: FindAllMarkers top genes + AverageExpression of cartilage/lineage panel on integration reference.",
  "Naming: atlas-style abbreviations (InflamC/EC/FC/HomC/RepC/HTC); cluster6 provisional because OA donor n=0.",
  "Do not equate raw cluster IDs with cell-type names in text; use annotated labels.",
  "PECAM1/PTPRC: no dedicated endothelial/immune cluster."
), con=file.path(DIR_SC, "GSE220243_cluster_annotation_notes_20261215.txt"))

# Remap byCluster DE with celltype
loc <- fread(file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_byCluster_20261215.csv"))
loc[, cluster := as.character(cluster)]
loc <- merge(loc, ann[, .(cluster, celltype_en, celltype_zh, confidence)], by="cluster", all.x=TRUE)
fwrite(loc, file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_byCluster_annotated_20261215.csv"))
sig <- loc[adj.P.Val_tissue < 0.05]
fwrite(sig, file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorPB_DEGs_sig_annotated_20261215.csv"))

# Label file with celltype
lab <- fread(file.path(DIR_SC, "GSE220243_clusterLoc_v2_allSinglet_labels_20261215.csv"))
lab[, cluster := as.character(cluster)]
lab <- merge(lab, ann[, .(cluster, celltype_en, celltype_zh)], by="cluster", all.x=TRUE)
fwrite(lab, file.path(DIR_SC, "GSE220243_clusterLoc_v2_allSinglet_labels_annotated_20261215.csv"))

meta <- fread(file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorCluster_PB_meta_20261215.csv"))
meta[, cluster := as.character(cluster)]
meta <- merge(meta, ann[, .(cluster, celltype_en, celltype_zh, confidence)], by="cluster", all.x=TRUE)
fwrite(meta, file.path(DIR_SC, "GSE220243_clusterLoc_v2_donorCluster_PB_meta_annotated_20261215.csv"))

# Per-celltype sig counts
summ <- sig[, .(n_sig_tissueFDR= .N, n_up=sum(logFC>0), n_down=sum(logFC<0)), by=.(cluster, celltype_en, celltype_zh, confidence)]
fwrite(summ[order(as.integer(cluster))], file.path(DIR_SC, "GSE220243_clusterLoc_v2_sig_by_celltype_summary_20261215.csv"))
print(ann)
print(summ[order(as.integer(cluster))])
log_msg("annotation DONE")
