## Annotation of GSE255460 clusters
source("config/config.R")
suppressPackageStartupMessages(library(data.table))
DIR_SC <- file.path(ROOT, "05_results", "scrna")
ann <- data.table(
  cluster = as.character(0:9),
  celltype_en = c(
    "HomC-like",
    "chondrocyte_unresolved",
    "RepC-like",
    "PRG4-related_unresolved",
    "InflamC-like",
    "FC",
    "EC-like_provisional",
    "HTC",
    "vascular_or_osteo_provisional",
    "myeloid_marker_provisional"
  ),
  celltype_zh = c(
    "Homeostatic-like chondrocytes (provisional)",
    "Chondrocytes (markers insufficient, kept as numbered cluster)",
    "Reparative-like chondrocytes (provisional)",
    "PRG4-related or unresolved chondrocyte subset",
    "Inflammatory chondrocytes (provisional)",
    "Fibrochondrocyte-like cells",
    "Effector-like chondrocytes (provisional)",
    "Hypertrophic chondrocytes",
    "Vascular or osteochondral border related (provisional)",
    "Myeloid marker population (provisional)"
  ),
  confidence = c("moderate","low","moderate","low","moderate","high","low","high","low_provisional","moderate_noncartilage"),
  key_markers = c(
    "FRZB;ENHO;CHRDL2;HSPA6",
    "COL27A1;PLCG2 (weak distinctive panel)",
    "HTRA1;ASPN;OGN;CRLF1",
    "MSMP;IGFBP5;GDF6;PIEZO2",
    "SAA1;STEAP4;SLPI;LCN2",
    "COL1A1;COL1A2;MMP2;CCN5",
    "C11orf96;HMGA1;TM4SF1;G0S2",
    "COL10A1;IBSP;SPP1;PHOSPHO1",
    "CALCRL;BGLAP;SPARCL1;COL4A1;APOE",
    "TFEC;NCF4;CYBB;CLEC7A;IQGAP2"
  ),
  rationale_zh = c(
    "FRZB/ENHO and similar homeostatic cartilage markers, moderate confidence.",
    "Top FindAllMarkers genes are weakly distinctive, so no standard subtype name is forced; the text can use cluster 1 with its markers.",
    "HTRA1/ASPN/OGN support a reparative-like label.",
    "MSMP/IGFBP5 and others are present, but evidence for a one-to-one match to standard atlases is insufficient.",
    "SAA1/STEAP4/SLPI/LCN2 support an inflammation-related label.",
    "COL1A1/COL1A2/MMP2 are clear, fibrochondrocyte-like.",
    "C11orf96 and others have been linked to effector clusters, but control coverage in this cohort is low, provisional.",
    "COL10A1/IBSP/SPP1 clearly indicate hypertrophic chondrocytes.",
    "CALCRL/COL4A1/SPARCL1/BGLAP do not fit a typical articular cartilage matrix cluster and may be vascular or osteochondral border related; control donor coverage is low, provisional.",
    "CYBB/CLEC7A/NCF4/TFEC are myeloid markers suggesting immune cell admixture; seen only in OA donors (Ctrl=0), not treated as a cartilage subtype."
  ),
  de_status = c(
    "DE_done_Ctrl3_OA8",
    "DE_done_Ctrl3_OA8",
    "descriptive_Ctrl2",
    "descriptive_Ctrl2",
    "DE_done_Ctrl3_OA8",
    "descriptive_Ctrl2",
    "descriptive_Ctrl1",
    "DE_done_Ctrl3_OA8",
    "descriptive_Ctrl1",
    "descriptive_Ctrl0"
  )
)
fwrite(ann, file.path(DIR_SC, "GSE255460_cluster_celltype_annotation_20261215.csv"))
writeLines(c(
  "GSE255460 annotations are PROVISIONAL and dataset-specific.",
  "Do not assume 1:1 identity with GSE220243 cluster IDs or names.",
  "Cluster9 myeloid markers -> label, not a cartilage subtype.",
  "Several clusters lack >=3 Control donors in PB meta -> descriptive only for OA vs Control DE."
), con=file.path(DIR_SC, "GSE255460_cluster_annotation_notes_20261215.txt"))

# attach names to sig if present
sigf <- file.path(DIR_SC, "GSE255460_clusterLoc_donorPB_DEGs_sig_20261215.csv")
if (file.exists(sigf)) {
  sig <- fread(sigf)
  sig[, cluster := as.character(cluster)]
  sig <- merge(sig, ann[, .(cluster, celltype_en, celltype_zh, confidence)], by="cluster", all.x=TRUE)
  fwrite(sig, file.path(DIR_SC, "GSE255460_clusterLoc_donorPB_DEGs_sig_annotated_20261215.csv"))
}
log_msg("GSE255460 provisional annotation written")
print(ann[, .(cluster, celltype_en, celltype_zh, confidence, de_status)])
