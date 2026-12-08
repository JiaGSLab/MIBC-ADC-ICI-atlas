# MIBC-ADC-ICI-atlas

Analysis code repository accompanying the manuscript:

> **Multi-omic profiling defines plasticity and vascular-immune architecture governing HER2 antibody-drug conjugate response in bladder cancer**

All **21 standalone scripts** in this repository correspond strictly **1-to-1** to the final analyses, statistical models and figures reported in the manuscript (Methods, **Figs. 1–7** and **Supplementary Figs. 1–9**; **Fig. 8** is a conceptual working model). Exploratory or discarded intermediate pipelines have been removed. Each script is self-contained, linear from top to bottom and configured via a single path/parameter block at the top of the file.

---

## Repository Structure & Manuscript Mapping

| Module | Script | Language | Manuscript Figures | Core Analysis |
| :--- | :--- | :---: | :--- | :--- |
| **01_scRNAseq** | `01_qc_harmony_annotation.R` | R | Fig. 1a–g; Supp. Fig. 1b–g | `decontX` ambient removal, sample-specific MAD QC (`368,390` clean nuclei), Harmony integration, 8 lineages / 55 subtypes, `CopyKAT` aneuploid classification (`169,743` malignant nuclei) |
| **01_scRNAseq** | `02_baseline_immune_and_cellchat.R` | R | Fig. 1d,g; Supp. Fig. 1g; Supp. Fig. 2a–g | `R_o/e`, patient-level exact Wilcoxon / Brunner–Munzel / CLR-Welch (`n = 24`), 16 T/NK subclusters (`ProjecTILs` + `UCell` 20 modules), 33-biopsy Spearman co-occurrence, `CellChat` |
| **01_scRNAseq** | `03_malignant_nmf_plasticity_and_erbb2.R` | R | Fig. 2a–d; Supp. Fig. 3a–f | Per-patient NMF (ranks 4–9, Jaccard ≥ 0.35 → 10 MPs, 0 *ERBB2* overlap), `consensusMIBC`, plasticity (`MP4 − MP9`), van Elteren & Firth logistic regression, 1:1 `log10(UMI)` caliper matching (`\|Δ\| ≤ 0.05`) |
| **01_scRNAseq** | `04_plasticity_deg_and_rtk_screen.R` | R | Fig. 3d–f; Supp. Fig. 3g; Supp. Fig. 5a | Global median plasticity (`−0.400`) patient-paired `edgeR` v4 QL (`n = 24`), paired Wilcoxon *IGF1R*, 23-RTK clinical screen, ADC escape genes (*NECTIN4*, *TACSTD2*, *CTSB*, *ABCB1*, *ABCG2*), TME orthogonality |
| **02_mIF_and_InVitro** | `01_mif_krt5_upk2_her2_quant.py` | Python | Fig. 2e–f | KRT5/UPK2/HER2 3-plex mIF (`2,106,279` cells, 8 sections / 6 patients): autofluorescence subtraction, `InstanSeg` + 3-µm non-overlapping rings, Otsu thresholding, paired Wilcoxon, 20,000-resample patient-weighted bootstrap, 128 × 128 µm local neighbourhood |
| **02_mIF_and_InVitro** | `02_emt_qpcr_and_cck8_ic50.R` | R | Fig. 2i–k | RT4 & T24 72 h StemXVivo EMT qRT-PCR (`2^−ΔΔCt` vs *GAPDH*), 72 h disitamab vedotin CCK-8 viability 3-parameter Hill fit (`drc::LL.3()`), replicate IC<sub>50</sub> Student's t-tests |
| **03_VisiumHD_Spatial** | `01_visiumhd_rctd_deconvolution.R` | R | Fig. 3a–c,h–j; Supp. Fig. 4a–e | 11 pretreatment FFPE Visium HD biopsies (6 CR, 5 non-CR), Space Ranger v3.0 8-µm bins, stratified scRNA-seq reference (`cap = 10,000`/lineage), `spacexr` RCTD v2.2.1 (`doublet` mode) |
| **03_VisiumHD_Spatial** | `02_perivascular_gradient_and_igf1_niche.R` | R | Fig. 3b–c,h–j; Supp. Fig. 4c–f; Supp. Fig. 5c,f,i–j | 25-µm concentric shells (0–200 µm) to nearest endothelial bin, CopyKAT aneuploid domain verification, 55-µm Visium benchmark (`GSE171351`), UMI-matched *IGF1R*+ bins (`n = 10`), *PAPPA*/*IGFBP7*/*MMP2*/*IGF1* perivascular proximity & spatial regression |
| **04_External_Cohorts_and_Pharmacogenomics** | `01_depmap_prism_gdsc2_ccle_analysis.R` | R | Fig. 2g–h; Fig. 3g; Supp. Fig. 6f | DepMap bladder expression (`n = 37`) & CRISPR Chronos (`n = 34`), PRISM linsitinib (`n = 24` bladder / `95` stratified), GDSC2 IGF1R-3801 (`n = 86`) & cisplatin (`n = 92` / `16`), CCLE RPPA HER2 / IRS1 / pAKT (Spearman + 95% bootstrap CI) |
| **04_External_Cohorts_and_Pharmacogenomics** | `02_pan_bladder_and_tcga_coupling.R` | R | Fig. 3h; Supp. Fig. 3h–i; Supp. Fig. 5b,h | 5 bladder cohorts (`n = 1,448`) + 10 TCGA epithelial cancers (`n = 4,451`) raw & ESTIMATE purity-adjusted Spearman correlations; external bladder snRNA-seq `GSE169379` (`n = 25` malignant; `n = 17` paired myeloid/fibroblast niche) |
| **04_External_Cohorts_and_Pharmacogenomics** | `03_clinical_cohorts_survival_and_zscore.R` | R | Fig. 4a–i; Supp. Fig. 6a–e,g | 9 external clinical cohorts (`IMvigor210`, `GSE176307`, `TCGA-BLCA` surgery/platinum interaction, `GSE70691`, `I-SPY2 GSE181574`, `transNOAH GSE50948`, `NCT02326974 / GSE243375`, `GSE114082`, `GSE55348`) harmonised to directional two-sided Z-scores |
| **05_Murine_Orthotopic_and_BulkRNA** | `01_murine_mri_volume_and_synergy.R` | R | Fig. 5a–g | Orthotopic MB49-hHER2OE 3.0-T MRI volumes: genetic *Igf1r*-KD (`n = 20`) Day 21 log-ANCOVA (4 Holm contrasts); pharmacological linsitinib (`n = 21`) linear mixed-effects (`lme4`), per-mouse slopes (6 Holm Welch t-tests), multiplicative log-ANCOVA synergy |
| **05_Murine_Orthotopic_and_BulkRNA** | `02_murine_bulk_rnaseq_deseq2_fgsea.R` | R | Fig. 5h–k | 16 endpoint tumours (`4/arm`, 2 sequencing batches): within-batch `DESeq2` v1.46.0 DEGs, VST cytotoxic T & M2 macrophage scores (MWU / Welch t-tests), pre-ranked `fgsea` (10,000 permutations) MSigDB Hallmark |
| **06_mIHC_Spatial_Proteomics** | `01_valis_registration_and_instanseg.py` | Python | Fig. 6a; Supp. Fig. 7a | 93 QC-passed whole slides (`57` patients: `44` discovery, `13` validation; `86` complete 18-plex), `VALIS` v1.1.0 serial registration, `InstanSeg` v0.1.1 segmentation & per-cell intensity extraction |
| **06_mIHC_Spatial_Proteomics** | `02_hierarchical_gating_13lineages.py` | Python | Supp. Fig. 1e–f; Supp. Fig. 7a–b | Mutually exclusive hierarchical gating across `33,003,718` cells into 13 lineages (conflict reduction `19.1% → 0.0%`; density rank preservation median ρ = 0.97) |
| **06_mIHC_Spatial_Proteomics** | `03_local_vessel_niches_and_cn_clustering.py` | Python | Fig. 6b–d; Supp. Fig. 2h; Supp. Fig. 7c–f; Supp. Fig. 8a–b,d–e | Within-tumour Ki-67 & vessel distances (`n = 38`), 50-µm perivascular enrichments (`n = 39`), single-vessel lymphoid vs α-SMA niches & PD-L1+, 40-µm `MiniBatchKMeans` CN1–CN10, 44-fold LOPO ARI, validation de novo cosine similarity, baseline & paired pre/post shifts |
| **06_mIHC_Spatial_Proteomics** | `04_delaunay_topology_and_spatial_prognosis.py` | Python | Fig. 6e–i; Supp. Fig. 8c,f–h | Delaunay CN adjacency (200 permutations), parameter-free equal-weighted two-axis spatial score (α-SMA-free), 277-pair CV screen, bladder-sparing CR & validation ROCs, 27-patient Z-score plane Fisher tests, unpenalised Efron Cox (`n = 26`), L2 (`λ = 0.05`) ablations |
| **07_HE_Computational_Pathology** | `01_shapley_18plex_feature_ranking.py` | Python | Supp. Fig. 9a–b | Exact exhaustive `2^14 = 16,384` subset Shapley attribution across 14 Fig. 6 spatial metrics on `n = 50` QC-passed slides → selects Top 12 spatial targets for H&E distillation |
| **07_HE_Computational_Pathology** | `02_train_uni2h_virtual_cn_10fold.py` | Python | Fig. 7a–b,g–i | Patient-level 10-fold CV (`n = 39` discovery; zero outcome labels), 20× Macenko tiles, fine-tuning final 2 blocks + LayerNorm of `UNI2-h` with L2-SP (`0.05`), `(1 − p_SMA)^2` aggregation, unit-normalised cross-covariance projection onto Top 12 targets |
| **07_HE_Computational_Pathology** | `03_cellvit_singlecell_and_lymphoid_clusters.py` | Python | Fig. 7a,f,h–i; Supp. Fig. 9c–e | Frozen `CellViT-SAM-H-x20` + `Lizard` 5-class typing (`≤64` 2×2 blocks, masking `p_SMA ≥ 0.35`): tumour-core lymphocyte proximity (`>35 µm` / `25 µm`), non-excluded tumour fraction, DBSCAN dense lymphoid clusters (`eps = 22 µm`, `min_samples = 6`) |
| **07_HE_Computational_Pathology** | `04_eval_he_survival_tcga_and_posttx.R` | R | Fig. 7b–i; Supp. Fig. 9c–e | Complete-case 50/50 H&E-only & quarter-weighted Clinical–H&E evaluation (`n = 50/47`, `52/49`, `46/43`), 1,000 bootstraps, 10,000 permutations, 12-month IPCW `timeROC`, `2^4 = 16` H&E Shapley, Efron Cox + LRT + `cox.zph`, zero-shot TCGA-BLCA (`n = 45` DFS / `79` PFS & OS), post-treatment virtual CN1 clearance (`n = 27` paired) |

---

## Software Environment

- **10x Genomics & alignment tools**: `Cell Ranger v7.0.1`, `Space Ranger v3.0`, `fastp v1.0.1`, `STAR v2.7.11b`, `Subread v2.1.1`.
- **R (`v4.5.2`)**: `Seurat v5.3.1`, `celda (decontX) v1.26.0`, `harmony`, `CopyKAT v1.1.0`, `NMF v0.28`, `UCell`, `ProjecTILs`, `CellChat v2.2.0`, `Enrichr v3.4`, `consensusMIBC`, `spacexr (RCTD) v2.2.1`, `edgeR v4`, `DESeq2 v1.46.0`, `fgsea v1.32.4`, `msigdbr v25.1.1`, `RANN`, `ppcor`, `logistf`, `drc`, `lme4`, `lmerTest`, `emmeans`, `survival`, `timeROC`, `pROC`, `qs2`.
- **Python (`v3.10.13 / v3.10.18`)**: `PyTorch v2.5.1+cu121`, `timm v1.0.27`, `scikit-learn v1.7.1`, `SciPy v1.12.0`, `scikit-image v0.25.2`, `Shapely v2.0.4`, `Pillow v12.2.0`, `openslide-python v1.4.6` (`openslide-bin v4.0.1.1`), `tifffile`, `opencv-python`, `VALIS v1.1.0`, `InstanSeg v0.1.1`, `QuPath v0.6.1`, `lifelines`, `UNI2-h`, `CellViT-SAM-H-x20`.

---

## Data Availability & Usage

1. **Controlled-access sequencing data** generated in this study (FFPE single-nucleus fixed RNA-seq and Visium HD spatial transcriptomics) are deposited in the National Genomics Data Center (NGDC) GSA-Human repository under accession **`HRA017484`** (https://ngdc.cncb.ac.cn/gsa-human/). Raw patient-level clinical identifiers are de-identified (`P01–P60`) and raw whole-slide images are not included in this repository.
2. **Public external cohorts** analysed in Modules 04 and 07 are available from NCI GDC (`TCGA-BLCA` and 10 epithelial TCGA cohorts), `IMvigor210CoreBiologies`, DepMap / CCLE / PRISM, GDSC2 and NCBI GEO (`GSE32894`, `GSE87304`, `GSE176307`, `GSE70691`, `GSE169379`, `GSE171351`, `GSE181574`, `GSE50948`, `GSE243375`, `GSE114082`, `GSE55348`).
3. **Configuration**: Every script places all configurable file paths and thresholds at the very top (`Section 0` in R / `Section 1` in Python). Update those paths to your local data directory and run sequentially within each module.

---

## Citation

Wenhui Chen<sup>†</sup>, Yan Mei<sup>†</sup>, Lingmin Kong<sup>†</sup>, Weibiao Wang, Huoming Li, Yichen Li, Yanjie Shen, Yuhong Wang, Zhenhuan Feng, Cheng Ma, Jinxin Guo, Liu Huang, Junjie He, Meiqin Li, Yan Guo, Junxing Chen<sup>*</sup>, Shi-Ting Feng<sup>*</sup>, Guangshuai Jia<sup>*</sup> & Huanjun Wang<sup>*</sup>. *Multi-omic profiling defines plasticity and vascular-immune architecture governing HER2 antibody-drug conjugate response in bladder cancer.* (In submission).

Correspondence: `chenjunx@mail.sysu.edu.cn`; `fengsht@mail.sysu.edu.cn`; `guangshuai.jia@gzhmu.edu.cn`; `wanghj45@mail.sysu.edu.cn`.
