#!/usr/bin/env Rscript

# ============================================================
# 01_visiumhd_rctd_deconvolution.R
# 11 例治疗前 FFPE 样本 Visium HD 空间转录组 RCTD 细胞类型反卷积 (doublet 模式)
# 直接沿用作者 RCTD_analysis.R 的分层下采样参考集策略 (每类细胞上限 10,000 个)
# 对应论文: Results 3–4, Fig. 2g–h, Fig. 3g–j, Supplementary Fig. 4a–b
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(spacexr)
  library(Matrix)
  library(dplyr)
  library(qs2)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
seu_ref_fp   <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
visium_dir   <- "data/VisiumHD/spaceranger_v3_outputs"  # 每例样本含 binned_outputs/square_008um
output_dir   <- "results/03_VisiumHD_Spatial/rctd"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 11 例治疗前 Visium HD 样本 (6 CR + 5 non-CR; 其中 9 例与 scRNA-seq 重叠)
visium_samples <- data.frame(
  sample_id = c("P11", "P14", "P15", "P18", "P21", "P23",
                "P07", "P08", "P10", "P13", "P19"),
  outcome   = c(rep("CR", 6), rep("non-CR", 5)),
  stringsAsFactors = FALSE
)

cap_per_celltype <- 10000  # 每种主谱系最多抽样 10,000 核，控制计算量同时保留谱系异质性
min_umi_bin      <- 20     # 过滤极低 UMI 噪声 bin
n_cores          <- 8

# -----------------------------
# 1. 构建匹配的 scRNA-seq 分层下采样参考对象 (RCTD Reference)
# -----------------------------
cat("正在加载 scRNA-seq 参考图谱...\n")
seu_ref <- qs_read(seu_ref_fp)

# 统一使用 8 个主谱系标签 (避免过细亚群在 8-µm 稀疏 bin 中引发共线性)
seu_ref$rctd_type <- as.character(seu_ref$major_lineage)
table(seu_ref$rctd_type)

# 对大类按 cap_per_celltype 分层随机下采样
keep_cells <- unlist(lapply(split(colnames(seu_ref), seu_ref$rctd_type), function(cells) {
  if (length(cells) > cap_per_celltype) sample(cells, cap_per_celltype) else cells
}), use.names = FALSE)

seu_sub    <- subset(seu_ref, cells = keep_cells)
ref_counts <- GetAssayData(seu_sub, assay = "RNA", layer = "counts")
ref_types  <- factor(seu_sub$rctd_type)
names(ref_types) <- colnames(seu_sub)
ref_nUMI   <- Matrix::colSums(ref_counts)

reference  <- Reference(ref_counts, ref_types, ref_nUMI)
cat("RCTD 参考集构建完成，细胞总数:", length(ref_types), "\n")
rm(seu_ref, seu_sub, ref_counts)
gc()

# -----------------------------
# 2. 逐样本读取 Visium HD 数据并运行 RCTD (doublet 模式)
# -----------------------------
summary_list <- list()

for (i in seq_len(nrow(visium_samples))) {
  sid     <- visium_samples$sample_id[i]
  out_grp <- visium_samples$outcome[i]
  cat(sprintf("\n[%d/%d] 正在处理 Visium HD 样本: %s (%s)\n",
              i, nrow(visium_samples), sid, out_grp))

  bin_dir <- file.path(visium_dir, sid, "binned_outputs", "square_008um")
  if (!dir.exists(bin_dir)) {
    warning("目录不存在，跳过: ", bin_dir)
    next
  }

  # 读取 Space Ranger v3.0 输出的表达矩阵与组织空间坐标
  hd_obj <- Load10X_Spatial(data.dir = bin_dir, bin.size = 8)
  counts <- GetAssayData(hd_obj, assay = "Spatial.008um", layer = "counts")
  coords <- GetTissueCoordinates(hd_obj)

  # 对齐坐标与表达矩阵并按 UMI 阈值过滤
  common_bc <- intersect(colnames(counts), rownames(coords))
  counts    <- counts[, common_bc, drop = FALSE]
  coords    <- coords[common_bc, c("x", "y"), drop = FALSE]
  nUMI      <- Matrix::colSums(counts)

  keep_bc <- names(nUMI)[nUMI >= min_umi_bin]
  counts  <- counts[, keep_bc, drop = FALSE]
  coords  <- coords[keep_bc, , drop = FALSE]
  nUMI    <- nUMI[keep_bc]
  cat("  保留有效空间 bin 数:", length(keep_bc), "\n")

  # 将像素坐标换算为微米坐标 (µm)，供后续欧氏距离与梯度分析直接使用
  sf_fp <- file.path(bin_dir, "spatial", "scalefactors_json.json")
  sf    <- jsonlite::fromJSON(sf_fp)
  um_per_px <- sf$microns_per_pixel
  coords_um <- data.frame(
    x = coords$x * um_per_px,
    y = coords$y * um_per_px,
    row.names = rownames(coords)
  )

  # 运行 RCTD (doublet 模式允许同一 bin 含最多两种主要细胞类型)
  puck   <- SpatialRNA(coords_um, counts, nUMI)
  myRCTD <- create.RCTD(puck, reference, max_cores = n_cores, UMI_min = min_umi_bin)
  myRCTD <- run.RCTD(myRCTD, doublet_mode = "doublet")

  # 提取反卷积结果，剔除未通过置信判定的 bin (spot_class == "reject")
  res_df <- myRCTD@results$results_df
  res_df$barcode   <- rownames(res_df)
  res_df$x_um      <- coords_um[rownames(res_df), "x"]
  res_df$y_um      <- coords_um[rownames(res_df), "y"]
  res_df$nUMI      <- nUMI[rownames(res_df)]
  res_df$sample_id <- sid
  res_df$outcome   <- out_grp

  res_conf <- res_df %>% filter(spot_class != "reject")

  # 保存每个样本的完整 RCTD 对象与置信注释表
  qs_save(myRCTD, file.path(output_dir, paste0(sid, "_RCTD_object.qs")))
  write.csv(res_conf, file.path(output_dir, paste0(sid, "_RCTD_confident_bins.csv")),
            row.names = FALSE)

  summary_list[[sid]] <- data.frame(
    sample_id       = sid,
    outcome         = out_grp,
    total_bins      = nrow(res_df),
    confident_bins  = nrow(res_conf),
    epithelial_bins = sum(res_conf$first_type %in% c("Malignant", "Epithelial")),
    endothelial_bins = sum(res_conf$first_type == "Endothelial"),
    stromal_bins    = sum(res_conf$first_type == "Fibroblast")
  )
}

# 汇总全部 11 例样本反卷积质控表
summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file.path(output_dir, "visiumhd_rctd_summary_11samples.csv"),
          row.names = FALSE)
print(summary_df)
cat("全部 11 例 Visium HD 样本 RCTD 反卷积完成!\n")
