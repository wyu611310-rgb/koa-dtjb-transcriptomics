# koa-dtjb-transcriptomics

Analysis code for the manuscript "Tissue-stratified multi-cohort transcriptomics and donor-level single-cell localization of knee osteoarthritis with network proximity analysis of Dingtong Jianbu Decoction".

## Structure

- config/: shared path settings
- 01_bulk_DE/: bulk preprocessing and differential expression
- 02_activity/: Hallmark GSVA, PROGENy and CollecTRI activity
- 03_scRNA/: single-cell processing, donor-level pseudobulk tests and synovial localization
- 03_metadata/: sample group tables for the bulk cohorts
- 04_network_pharmacology/: TCMSP formula targets, Open Targets intersection, STRING PPI and enrichment
- 05_network_proximity/: STRING network proximity and proxy-herb drop sensitivity
- 06_docking/: receptor preparation, re-docking, docking and docking figures
- 07_figures/: figure panels, composites and Table 2

Run every script from the repository root.
## Run order

1. 01_bulk_DE/02_prepare_samples.R
2. 01_bulk_DE/03_prepare_matrices.R
3. 01_bulk_DE/04_deg_and_qc.R
4. 01_bulk_DE/05_DEG_replication_meta.R
5. 01_bulk_DE/06_deseq2_gse114007.R
6. 02_activity/07_gsva_decoupler.R
7. 02_activity/08_progeny_ulm_collectri.R
8. 03_scRNA/11_scrna_gse220243_cluster_donorPB.R
9. 03_scRNA/13_scrna_gse220243_annotate_clusters.R
10. 03_scRNA/12_scrna_gse255460_prepare_sparse_from_RAW.R
11. 03_scRNA/15_scrna_gse255460_cluster_donorPB.R
12. 03_scRNA/16_scrna_gse255460_annotate_clusters.R
13. 03_scRNA/20_scrna_PB_GSVA_decoupleR.R
14. 03_scRNA/22_scrna_synovium_stage1.R GSE248453
15. 03_scRNA/22_scrna_synovium_stage1.R GSE152805
16. 03_scRNA/23_scrna_synovium_stage2.R
17. 03_scRNA/24_scrna_synovium_figures.R
18. 04_network_pharmacology/09_tcmsp_12herbs_extract.R
19. 04_network_pharmacology/14_netpharm_overlap_cartilage_DEGs.R
20. 04_network_pharmacology/fetch_opentargets_MONDO_0005416.py
21. 04_network_pharmacology/20_netpharm_OT_PPI_enrich.R
22. 05_network_proximity/19_network_proximity_STRING.R
23. 05_network_proximity/21_network_proximity_proxyDrop_sensitivity.R
24. 06_docking/run_redocking.py
25. 06_docking/run_docking_compounds.py
26. 06_docking/02_docking_figures.R
27. 07_figures/prep_fig2a_heatmap_vst.R
28. 07_figures/prep_fig4_overview_umap_dot.R
29. 07_figures/fig2abc_bulk_panels.R
30. 07_figures/fig4_overview.R
31. 07_figures/fig3abc_cartilage_activity.R
32. 07_figures/fig3def_synovium_activity.R
33. 07_figures/fig4ghi_cluster_tests.R
34. 07_figures/fig4j_m_pseudobulk_activity.R
35. 07_figures/fig5ae_synovium_umap.R
36. 07_figures/fig6a_network.R
37. 07_figures/fig2d_fig6bc_panels.R
38. 07_figures/fig1_flowchart.py
39. 07_figures/compose_and_tables.py

## Software

- R 4.5.0
- Python 3.13.5
- limma 3.66.0
- DESeq2 1.46.0
- edgeR 4.8.2
- metafor 5.2-1
- GSVA 2.0.5
- decoupleR 2.12.0
- Seurat 5.2.1
- Harmony 2.0.5
- scDblFinder 1.24.10
- SoupX 1.6.2
- igraph 2.1.4
- clusterProfiler 4.18.4
- AutoDock Vina 1.2.5
- Open Babel 3.1.1
- RDKit 2026.09.3
- Meeko 0.8.0

Set VINA_BIN if the vina executable is not on PATH.

## Data sources

Place downloaded files under 02_raw_geo/ as shown below.

GEO series pages: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=<GSE id>

- GSE114007: supplementary raw count file, saved as 02_raw_geo/GSE114007_raw_counts.xlsx
- GSE117999, GSE55457, GSE55235, GSE206848, GSE82107: series matrix files, saved as 02_raw_geo/<GSE id>_series_matrix.txt.gz
- Platform annotations GPL20844, GPL570 and GPL96: saved in 02_raw_geo/gpl/
- GSE220243: GSE220243_RAW.tar and the series matrix, saved in 02_raw_geo/scRNA/GSE220243/. Extract the tar and place the 12 cartilage samples (CartNorm1-6, CartOA1-6) as 02_raw_geo/scRNA/GSE220243/extracted/cartilage_10x/<sample>/barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz
- GSE255460: GSE255460_RAW.tar, saved in 02_raw_geo/scRNA/GSE255460/
- GSE248453: GSE248453_RAW.tar, extracted in 02_raw_geo/scRNA/GSE248453/
- GSE152805: GSE152805_RAW.tar, extracted in 02_raw_geo/scRNA/GSE152805_synovium/
- STRING v12.0 human files 9606.protein.links.v12.0.txt.gz, 9606.protein.info.v12.0.txt.gz and 9606.protein.aliases.v12.0.txt.gz: https://string-db.org/cgi/download, saved in 02_raw_geo/STRING/
- Open Targets MONDO_0005416 (platform 26.09): downloaded by 04_network_pharmacology/fetch_opentargets_MONDO_0005416.py
- CollecTRI: downloaded by 02_activity/08_progeny_ulm_collectri.R from https://rescued.omnipathdb.org/CollecTRI.csv
- TCMSP: https://www.tcmsp-e.com/. The script reads a local snapshot file (.rda) with an object named tcmsp and the columns Herb_cn_name, Molecule_name, MOL_ID, OB, DL, Target_full_name and Target. Place it at 02_raw_geo/tcmsp/tcmnp_sysdata.rda or set TCMSP_SNAPSHOT. The herb names in the snapshot are Chinese, so the scripts keep these names as lookup keys.
- PDB structures 5KIR, 2PRG, 1KV2 and 1X70 and PubChem compound structures: downloaded by the docking scripts.

## Seeds

- 20261215: single-cell integration, clustering, pseudobulk activity and network proximity permutations
- 20261216: docking

## Revision scripts (added after release v1.0.0)

These scripts were added during revision. They are on the main branch and are not part of the Zenodo v1.0.0 archive.

- 01_bulk_DE/25_sensitivity_GSE55457_ageSex_and_REML2_20261218.R: GSE55457 age and sex adjusted model for the 55 synovial DEGs, and REML pooling of the two synovial check cohorts GSE206848 and GSE82107. It reads the outputs of the bulk scripts above.
- 07_figures/fig1_flowchart_v3.py: Fig. 1 version 3. It stops if the output file already exists.

The isorhamnetin-PTGS2 sensitivity docking used the same receptor, grid box and settings as 06_docking/run_docking_compounds.py.
