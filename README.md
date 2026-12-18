# MIBC-ADC-ICI-atlas

Analysis code accompanying the manuscript:

> **Multi-omic profiling defines plasticity and vascular-immune architecture shaping HER2-ADC immunotherapy response in bladder cancer**

This repository contains 21 analysis scripts organised by experimental modality, covering data processing, statistical modelling and figure generation (**Figs. 1–7** and **Supplementary Figs. 1–9**; **Fig. 8** is a schematic working model).

---

## Repository Structure & Figure Mapping

| Module | Script | Language | Figures | Description |
| :--- | :--- | :---: | :--- | :--- |
| **01_scRNAseq** | `01_qc_harmony_annotation.R` | R | Fig. 1a–g; Supp. Fig. 1b–g | Ambient RNA removal (`decontX`), single-nucleus QC, Harmony integration, lineage/subtype annotation and `CopyKAT` malignancy classification |
| **01_scRNAseq** | `02_baseline_immune_and_cellchat.R` | R | Fig. 1d,g; Supp. Fig. 1g; Supp. Fig. 2a–g | Compartment enrichment (`R_o/e`), baseline cellular composition comparisons, T/NK functional module scoring (`UCell`) and `CellChat` intercellular communication |
| **01_scRNAseq** | `03_malignant_nmf_plasticity_and_erbb2.R` | R | Fig. 2a–d; Supp. Fig. 3a–f | Malignant consensus NMF metaprogrammes (MP1–MP10), `consensusMIBC` correlation, basal–luminal plasticity scoring and *ERBB2* association analyses |
| **01_scRNAseq** | `04_plasticity_deg_and_rtk_screen.R` | R | Fig. 3d–f,h; Supp. Fig. 3e,g; Supp. Fig. 5a | Within-patient paired differential expression (`edgeR`), RTK and ADC resistance gene screening, *IGF1* cellular source profiling and TME correlation |
| **02_mIF_and_InVitro** | `01_mif_krt5_upk2_her2_quant.py` | Python | Fig. 2e–f | Three-plex mIF (KRT5/UPK2/HER2) nuclear segmentation (`InstanSeg`), perinuclear intensity quantification and lineage-stratified HER2 comparisons |
| **02_mIF_and_InVitro** | `02_emt_qpcr_and_cck8_ic50.R` | R | Fig. 2i–k | *In vitro* EMT induction qRT-PCR quantification and disitamab vedotin CCK-8 dose–response curve fitting (`IC50` / `EC50`) |
| **03_VisiumHD_Spatial** | `01_visiumhd_rctd_deconvolution.R` | R | Fig. 3a–c,h–j; Supp. Fig. 4a–e | Visium HD (8-µm bin) spatial transcriptomics cell-type deconvolution using `spacexr` (RCTD) |
| **03_VisiumHD_Spatial** | `02_perivascular_gradient_and_igf1_niche.R` | R | Fig. 3b–c,h–j; Supp. Fig. 4c–f; Supp. Fig. 5c,f,i–j | Perivascular spatial expression gradients, 55-µm Visium comparison, UMI-matched *IGF1R*+ bin analysis and stromal *PAPPA*/*MMP2*/*IGF1* niche modelling |
| **04_External_Cohorts_and_Pharmacogenomics** | `01_depmap_prism_gdsc2_ccle_analysis.R` | R | Fig. 2g–h; Fig. 3g; Supp. Fig. 6f | Cell-line transcriptomic, RPPA proteomic (CCLE), CRISPR dependency (DepMap) and drug sensitivity (PRISM, GDSC2) analyses |
| **04_External_Cohorts_and_Pharmacogenomics** | `02_pan_bladder_and_tcga_coupling.R` | R | Fig. 3h; Supp. Fig. 3h–i; Supp. Fig. 5b,h | Bulk bladder cancer and pan-TCGA correlations (raw and purity-adjusted) and external snRNA-seq (`GSE169379`) validation |
| **04_External_Cohorts_and_Pharmacogenomics** | `03_clinical_cohorts_survival_and_zscore.R` | R | Fig. 4a–i; Supp. Fig. 6a–e,g | Survival, treatment-interaction and response analyses across nine external clinical cohorts |
| **05_Murine_Orthotopic_and_BulkRNA** | `01_murine_mri_volume_and_synergy.R` | R | Fig. 5a–g | Orthotopic murine bladder tumour MRI volumetry, growth-slope modelling and combination synergy testing |
| **05_Murine_Orthotopic_and_BulkRNA** | `02_murine_bulk_rnaseq_deseq2_fgsea.R` | R | Fig. 5h–k | Murine tumour bulk RNA-seq differential expression (`DESeq2`), immune module scoring and MSigDB Hallmark `fgsea` |
| **06_mIHC_Spatial_Proteomics** | `01_valis_registration_and_instanseg.py` | Python | Fig. 6a; Supp. Fig. 7a | Whole-slide 18-plex mIHC serial registration (`VALIS`), nuclear segmentation (`InstanSeg`) and single-cell marker quantification |
| **06_mIHC_Spatial_Proteomics** | `02_hierarchical_gating_13lineages.py` | Python | Supp. Fig. 1e–f; Supp. Fig. 7a–b | Hierarchical single-cell gating across 18 markers into 13 cell lineages |
| **06_mIHC_Spatial_Proteomics** | `03_local_vessel_niches_and_cn_clustering.py` | Python | Fig. 6b–d; Supp. Fig. 2h; Supp. Fig. 7c–d; Supp. Fig. 8a–b,d–e | Perivascular niche co-enrichment, cellular neighbourhood clustering (CN1–CN10), stability analyses and pre/post-treatment comparisons |
| **06_mIHC_Spatial_Proteomics** | `04_delaunay_topology_and_spatial_prognosis.py` | Python | Fig. 6e–i; Supp. Fig. 7e–f; Supp. Fig. 8c,f–h | Delaunay spatial neighbourhood adjacency, two-axis spatial score construction, ROC/survival evaluation and ablation analyses |
| **07_HE_Computational_Pathology** | `01_shapley_18plex_feature_ranking.py` | Python | Supp. Fig. 9a–b | Shapley feature attribution across 18-plex spatial proteomics and bulk-abundance metrics |
| **07_HE_Computational_Pathology** | `02_train_uni2h_virtual_cn_10fold.py` | Python | Fig. 7a–b,g–i | Ten-fold cross-validated fine-tuning of `UNI2-h` on routine H&E tiles for virtual cellular-neighbourhood inference |
| **07_HE_Computational_Pathology** | `03_cellvit_singlecell_and_lymphoid_clusters.py` | Python | Fig. 7a,f,h–i; Supp. Fig. 9c–e | Single-cell nuclear segmentation/typing (`CellViT-SAM-H-x20`) and spatial lymphoid infiltration quantification on H&E slides |
| **07_HE_Computational_Pathology** | `04_eval_he_survival_tcga_and_posttx.R` | R | Fig. 7b–i; Supp. Fig. 9c–e | Routine H&E model evaluation, TCGA-BLCA external survival validation, Shapley decomposition and post-treatment remodelling analysis |

---

## Software Environment

- **10x Genomics & alignment tools**: `Cell Ranger v7.0.1`, `Space Ranger v3.0`, `fastp v1.0.1`, `STAR v2.7.11b`, `Subread v2.1.1`.
- **R (`v4.5.2`)**: `Seurat v5.3.1`, `decontX v1.26.0` (or `celda`), `harmony`, `CopyKAT v1.1.0`, `NMF v0.28`, `UCell`, `CellChat v2.2.0`, `enrichR v3.4`, `consensusMIBC`, `spacexr (RCTD) v2.2.1`, `edgeR v4`, `DESeq2 v1.46.0`, `fgsea v1.32.4`, `msigdbr v25.1.1`, `RANN`, `ppcor`, `coin`, `brunnermunzel`, `logistf`, `drc`, `lme4`, `lmerTest`, `emmeans`, `survival`, `timeROC`, `pROC`, `dplyr`, `tidyr`, `ggplot2`, `qs2`.
- **Python (`v3.10.13 / v3.10.18`)**: `PyTorch v2.5.1+cu121`, `timm v1.0.27`, `scikit-learn v1.7.1`, `SciPy v1.12.0`, `scikit-image v0.25.2`, `Shapely v2.0.4`, `Pillow v12.2.0`, `openslide-python v1.4.6` (`openslide-bin v4.0.1.1`), `tifffile`, `VALIS v1.1.0`, `InstanSeg v0.1.1`, `QuPath v0.6.1`, `lifelines`, `UNI2-h`, `CellViT-SAM-H-x20`.

---

## Data Availability & Usage

1. **Controlled-access human sequencing data** generated in this study (FFPE single-nucleus fixed RNA-seq and Visium HD spatial transcriptomics) are deposited in the National Genomics Data Center (NGDC) GSA-Human repository under accession **`HRA017484`** within BioProject **`PRJCA060282`** (https://ngdc.cncb.ac.cn/gsa-human/; https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA060282). Raw patient-level clinical identifiers are de-identified (`P01–P60`) and raw whole-slide images are not included in this repository.
2. **Orthotopic murine bladder tumour bulk RNA-seq data** (`n = 16` tumours across four treatment arms) are deposited in NGDC GSA under accession **`CRA056249`** within the same BioProject **`PRJCA060282`** (https://ngdc.cncb.ac.cn/gsa/browse/CRA056249; https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA060282).
3. **Public external cohorts** analysed in Modules 04 and 07 are available from NCI GDC (`TCGA-BLCA` and 11 epithelial TCGA cohorts), `IMvigor210CoreBiologies`, DepMap / CCLE / PRISM, GDSC2 and NCBI GEO (`GSE32894`, `GSE87304`, `GSE176307`, `GSE70691`, `GSE169379`, `GSE171351`, `GSE181574`, `GSE50948`, `GSE243375`, `GSE114082`, `GSE55348`).
4. **Configuration**: File paths and parameters are configured at the top of each script. Update the input/output paths to your local data directory and run scripts sequentially within each module.

---

## Citation

Wenhui Chen<sup>†</sup>, Yan Mei<sup>†</sup>, Lingmin Kong<sup>†</sup>, Weibiao Wang, Huoming Li, Yichen Li, Yanjie Shen, Yuhong Wang, Zhenhuan Feng, Cheng Ma, Liu Huang, Junjie He, Meiqin Li, Yan Guo, Junxing Chen<sup>*</sup>, Shi-Ting Feng<sup>*</sup>, Guangshuai Jia<sup>*</sup> & Huanjun Wang<sup>*</sup>. *Multi-omic profiling defines plasticity and vascular-immune architecture shaping HER2-ADC immunotherapy response in bladder cancer.* (In submission).

Contact: Wenhui Chen (`chenwh@mail.ustc.edu.cn`).
