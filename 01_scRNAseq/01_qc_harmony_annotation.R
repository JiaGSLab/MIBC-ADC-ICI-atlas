#!/usr/bin/env Rscript

# ============================================================
# 01_qc_harmony_annotation.R
# 单核 FFPE RNA-seq (10x Flex) 质控、去污染、Harmony 整合、注释与 CopyKAT
# 对应论文: Results 1, Fig. 1e–f, Supplementary Fig. 1d,g
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(celda)
  library(Harmony)
  library(copykat)
  library(dplyr)
  library(Matrix)
  library(future)
  library(future.apply)
  library(qs2)
})

options(future.globals.maxSize = 600 * 1024^3)
set.seed(123)

# -----------------------------
# 0. 路径与核心参数设置
# -----------------------------
cellranger_dir <- "data/scRNAseq/cellranger_outs"     # 各样本 Cell Ranger (v7.0.1) filtered_feature_bc_matrix 根目录
sample_meta_fp <- "data/clinical/sample_info.csv"     # 33 例 FFPE 活检样本元数据 (29 例患者: 24 Pre + 9 Post)
output_dir     <- "results/01_scRNAseq"
copykat_dir    <- file.path(output_dir, "copykat_output")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(copykat_dir, showWarnings = FALSE, recursive = TRUE)

# 核心质控阈值 (与论文 Methods 保持一致)
min_genes        <- 200
min_umis         <- 200
max_hb_pct       <- 1.0
complexity_range <- c(0.80, 0.98)   # log10(nFeature_RNA) / log10(nCount_RNA)
mad_k            <- 3               # 样本内 MAD 离群值倍数
n_pcs            <- 50
n_workers        <- 12

# 经典大类注释 Marker
canonical_markers <- list(
  Epithelial  = c("EPCAM", "KRT7", "KRT19", "ERBB2", "UPK2", "KRT5"),
  T_NK        = c("CD3D", "CD3E", "CD8A", "CD4", "NKG7"),
  B_Plasma    = c("MS4A1", "CD79A", "MZB1", "JCHAIN"),
  Myeloid     = c("LYZ", "CD68", "CD163", "CD1C", "CPA3"),
  Fibroblast  = c("DCN", "COL1A1", "LUM"),
  Mural       = c("ACTA2", "RGS5", "PDGFRB"),
  Endothelial = c("PECAM1", "VWF", "CDH5")
)

# -----------------------------
# 1. 逐样本读取、decontX 去环境 RNA 与 MAD 质控
# -----------------------------
sample_info <- read.csv(sample_meta_fp, stringsAsFactors = FALSE)
sample_info <- sample_info[sample_info$assay == "FFPE_Flex", ]
cat("共读取 FFPE 单核样本数:", nrow(sample_info), "\n")

is_mad_outlier <- function(x, nmads = 3, both_sides = TRUE) {
  med <- median(x, na.rm = TRUE)
  dev <- mad(x, na.rm = TRUE)
  if (both_sides) {
    return(x < (med - nmads * dev) | x > (med + nmads * dev))
  } else {
    return(x > (med + nmads * dev))
  }
}

seu_list <- list()
for (i in seq_len(nrow(sample_info))) {
  samp_id <- sample_info$sample_id[i]
  mat_dir <- file.path(cellranger_dir, samp_id, "filtered_feature_bc_matrix")
  counts  <- Read10X(data.dir = mat_dir)

  # 先做极基础过滤，避免空液滴拖慢 decontX
  keep_cells <- colSums(counts > 0) > min_genes & colSums(counts) > min_umis
  counts     <- counts[, keep_cells, drop = FALSE]

  # 1) decontX 去除环境游离 RNA 污染
  dc_res       <- decontX(counts)
  clean_counts <- round(dc_res$decontXcounts)

  obj <- CreateSeuratObject(counts = clean_counts, project = samp_id, min.cells = 0, min.features = 0)
  obj$sample_id  <- samp_id
  obj$patient_id <- sample_info$patient_id[i]
  obj$timepoint  <- sample_info$timepoint[i]   # Pre / Post
  obj$outcome    <- sample_info$outcome[i]     # CR / non-CR

  # 2) 计算线粒体、血红蛋白比例与转录本复杂度
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.hb"]] <- PercentageFeatureSet(obj, pattern = "^HB[^(P)]")
  obj$log10_complexity <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)

  # 3) 样本内 MAD 过滤 + 绝对阈值过滤
  bad_umi  <- is_mad_outlier(log10(obj$nCount_RNA), nmads = mad_k, both_sides = TRUE)
  bad_gene <- is_mad_outlier(log10(obj$nFeature_RNA), nmads = mad_k, both_sides = TRUE)
  bad_mt   <- is_mad_outlier(obj$percent.mt, nmads = mad_k, both_sides = FALSE)
  bad_hb   <- obj$percent.hb > max_hb_pct
  bad_comp <- obj$log10_complexity < complexity_range[1] | obj$log10_complexity > complexity_range[2]

  keep <- !(bad_umi | bad_gene | bad_mt | bad_hb | bad_comp)
  obj  <- subset(obj, cells = colnames(obj)[keep])
  seu_list[[samp_id]] <- obj
  cat(sprintf("  [%02d/%02d] %s 质控后保留细胞核: %d\n", i, nrow(sample_info), samp_id, ncol(obj)))
}

# 合并全部 33 个 FFPE 样本 (约 371,064 个核)
seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list))
seu <- JoinLayers(seu)
rm(seu_list); gc()

# -----------------------------
# 2. 标准化、细胞周期回归、PCA 与 Harmony 去批次整合
# -----------------------------
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)

# 细胞周期打分，并在 ScaleData 中回归 S 期、G2M 期与线粒体比例
seu <- CellCycleScoring(
  seu,
  s.features   = cc.genes.updated.2019$s.genes,
  g2m.features = cc.genes.updated.2019$g2m.genes
)
seu <- ScaleData(seu, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
seu <- RunPCA(seu, npcs = n_pcs, verbose = FALSE)

# 按患者进行 Harmony 批次整合
seu <- RunHarmony(seu, group.by.vars = "patient_id", dims.use = 1:n_pcs, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:n_pcs)
seu <- FindClusters(seu, resolution = 0.8)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:n_pcs)

# -----------------------------
# 3. 去除内皮-周细胞双细胞并注释 8 大类与 55 亚群
# -----------------------------
# 按典型 marker 点图人工核查簇身份，剔除同时高表达 PECAM1/VWF 与 RGS5/PDGFRB 的双细胞簇 (2,674 个核)
# 实际运行后请根据 DotPlot 结果填入双细胞簇号与注释映射表
p_dot <- DotPlot(seu, features = unique(unlist(canonical_markers))) + RotatedAxis()
ggsave(file.path(output_dir, "qc_major_markers_dotplot.pdf"), p_dot, width = 14, height = 8)

doublet_clusters <- c()  # 填入检出的内皮-周细胞双细胞 cluster ID
if (length(doublet_clusters) > 0) {
  seu <- subset(seu, idents = setdiff(levels(seu), doublet_clusters))
}

# 说明: 大类标签保存在 seu$major_lineage (Epithelial, T_NK, B_Plasma, Myeloid, Fibroblast, Mural, Endothelial)
# 各大类分别单独提取子集重复 Normalize/Harmony/Clustering 获得 55 个精细亚群 (t01–t16, b01–b09, m01–m14, s01–s14)
qs_save(seu, file.path(output_dir, "seu_integrated_clean.qs"))

# -----------------------------
# 4. CopyKAT 按样本区分非整倍体恶性细胞与二倍体正常尿路上皮
# -----------------------------
copykat_sample <- function(obj, samp) {
  rawmat <- GetAssayData(obj, assay = "RNA", layer = "counts")
  Idents(obj) <- "major_lineage"

  # 以非上皮细胞 (免疫 + 基质 + 内皮) 作为二倍体正常细胞参考
  norm_cells <- ""
  if (length(unique(obj$major_lineage)) > 1) {
    norm_cells <- WhichCells(obj, idents = "Epithelial", invert = TRUE)
    if (length(norm_cells) < 50) norm_cells <- ""
  }

  res <- copykat(
    rawmat          = as.matrix(rawmat),
    id.type         = "S",
    cell.line       = "no",
    norm.cell.names = norm_cells,
    win.size        = 15,
    KS.cut          = 0.1,
    LOW.DR          = 0.02,
    UP.DR           = 0.1,
    sam.name        = samp,
    distance        = "spearman",
    n.cores         = 1
  )
  gc()
  return(res)
}

old_wd <- setwd(copykat_dir)
obj_list <- SplitObject(seu, split.by = "sample_id")
plan(multisession, workers = n_workers)

copykat_list <- future_lapply(
  names(obj_list),
  function(samp) {
    cat("正在运行 CopyKAT:", samp, "\n")
    copykat_sample(obj_list[[samp]], samp = samp)
  },
  future.seed = TRUE
)
plan(sequential)
setwd(old_wd)

# 汇总各样本 aneuploid / diploid 预测结果写回 Seurat 对象
pred_files <- list.files(copykat_dir, pattern = "_copykat_prediction\\.txt$", full.names = TRUE)
pred_df    <- do.call(rbind, lapply(pred_files, read.table, header = TRUE, stringsAsFactors = FALSE))
rownames(pred_df) <- pred_df$cell.names

seu$copykat_pred <- pred_df[colnames(seu), "copykat.pred"]
# 上皮细胞中判定为 aneuploid 者定为 Malignant (169,743 核)，其余上皮保留为 Epithelial
seu$compartment <- ifelse(
  seu$major_lineage == "Epithelial" & seu$copykat_pred == "aneuploid",
  "Malignant",
  seu$major_lineage
)

qs_save(seu, file.path(output_dir, "seu_final_annotated_368390.qs"))
cat("完成！最终 8 大类分布如下:\n")
print(table(seu$compartment))
