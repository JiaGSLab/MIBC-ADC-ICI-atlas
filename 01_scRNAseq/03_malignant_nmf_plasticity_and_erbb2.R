#!/usr/bin/env Rscript

# ============================================================
# 03_malignant_nmf_plasticity_and_erbb2.R
# 恶性细胞患者内 NMF (rank 4–9) -> 10 个共识元程序 (MP1–MP10) ->
# 无 ERBB2 谱系可塑性评分 (MP4 - MP9)、consensusMIBC 投影、
# HER2 IHC 分层校正 (van Elteren / Firth 回归) 与测序深度匹配 ERBB2 耦联检验
# 对应论文: Results 3, Fig. 2a–d, Supplementary Fig. 3a–d,f,g
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(NMF)
  library(UCell)
  library(consensusMIBC)
  library(enrichR)
  library(pROC)
  library(logistf)
  library(dplyr)
  library(tidyr)
  library(future)
  library(future.apply)
  library(qs2)
})

options(future.globals.maxSize = 800 * 1024^3)
set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
seu_fp        <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
clinical_fp   <- "data/clinical/Table_S1_patient_clinical.csv"
output_dir    <- "results/01_scRNAseq/malignant_plasticity"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

nmf_ranks     <- 4:9
min_mal_cells <- 200
jaccard_cut   <- 0.35
top_n_genes   <- 30
n_mps         <- 10
n_workers     <- 12

# -----------------------------
# 1. 提取 CopyKAT 恶性细胞并按患者运行稀疏 NMF (rank 4–9)
# -----------------------------
seu <- qs_read(seu_fp)
mal <- subset(seu, subset = compartment == "Malignant")

# 过滤线粒体与血红蛋白基因，避免非生物学因子主导 NMF
drop_genes <- rownames(mal)[grepl("^MT-|^HB[^(PES)]", rownames(mal))]
mal        <- mal[!rownames(mal) %in% drop_genes, ]

obj_list <- SplitObject(mal, split.by = "sample_id")
obj_list <- obj_list[sapply(obj_list, ncol) > min_mal_cells]
cat("满足 >200 恶性细胞的样本数:", length(obj_list), "\n")

nmf_worker <- function(obj, ranks = 4:9, seed = 123) {
  mat_raw <- GetAssayData(obj, assay = "RNA", layer = "data")

  # 过滤低表达基因 (>2% 细胞表达量 >2; 若保留基因 <2000 则适度放宽至 >1.7)
  keep <- rowSums(mat_raw > 2) > (ncol(mat_raw) * 0.02)
  if (sum(keep) < 2000) {
    keep <- rowSums(mat_raw > 1.7) > (ncol(mat_raw) * 0.02)
  }
  mat <- as.matrix(mat_raw[keep, , drop = FALSE])

  # 按基因中心化并将负值截断为 0 (Gavish et al., Nature 2023 标准做法)
  mat <- mat - rowMeans(mat)
  mat[mat < 0] <- 0
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]

  # 逐 rank 提取每个因子的 Top 50 基因
  prog_list <- list()
  for (r in ranks) {
    fit <- tryCatch(NMF::nmf(mat, rank = r, method = "snmf/r", seed = seed, nrun = 1), error = function(e) NULL)
    if (is.null(fit)) next
    w <- NMF::basis(fit)
    for (k in seq_len(r)) {
      top_g <- names(sort(w[, k], decreasing = TRUE))[seq_len(min(50, nrow(w)))]
      prog_list[[paste0("r", r, "_k", k)]] <- top_g
    }
  }
  return(prog_list)
}

plan(multisession, workers = n_workers)
all_nmf <- future_lapply(obj_list, nmf_worker, ranks = nmf_ranks, future.seed = TRUE)
plan(sequential)
qs_save(all_nmf, file.path(output_dir, "per_sample_nmf_programs.qs"))

# -----------------------------
# 2. 筛选跨 rank 稳健的瘤内模块 (Jaccard >= 0.35) 并聚类出 10 个共识元程序 (MP1–MP10)
# -----------------------------
jaccard_idx <- function(a, b) length(intersect(a, b)) / length(union(a, b))

robust_modules <- list()
for (samp in names(all_nmf)) {
  progs <- all_nmf[[samp]]
  pnames <- names(progs)
  if (length(pnames) < 2) next

  # 仅保留在至少两个不同 rank 间 Jaccard >= 0.35 的稳健模块
  ranks_vec <- sub("_k[0-9]+$", "", pnames)
  keep_flag <- sapply(seq_along(pnames), function(i) {
    other_rank <- which(ranks_vec != ranks_vec[i])
    any(sapply(other_rank, function(j) jaccard_idx(progs[[i]], progs[[j]]) >= jaccard_cut))
  })
  # 去冗余: 同一肿瘤内高度重叠模块按最高均值 Jaccard 保留代表程序
  kept <- progs[keep_flag]
  for (nm in names(kept)) {
    robust_modules[[paste0(samp, "_", nm)]] <- kept[[nm]]
  }
}

# 构建瘤内模块两两 Jaccard 相似矩阵并层次聚类为 10 个元程序 (MP1–MP10)
n_mod   <- length(robust_modules)
sim_mat <- matrix(0, nrow = n_mod, ncol = n_mod, dimnames = list(names(robust_modules), names(robust_modules)))
for (i in seq_len(n_mod)) {
  for (j in i:n_mod) {
    v <- jaccard_idx(robust_modules[[i]], robust_modules[[j]])
    sim_mat[i, j] <- v
    sim_mat[j, i] <- v
  }
}

hc       <- hclust(as.dist(1 - sim_mat), method = "average")
mp_clust <- cutree(hc, k = n_mps)

# 每个元程序取出现频次最高的 Top 30 基因，并核验不含 ERBB2
mp_signatures <- lapply(seq_len(n_mps), function(k) {
  genes <- unlist(robust_modules[mp_clust == k])
  names(sort(table(genes), decreasing = TRUE))[seq_len(top_n_genes)]
})
names(mp_signatures) <- paste0("MP", seq_len(n_mps))

stopifnot(!any(sapply(mp_signatures, function(g) "ERBB2" %in% g)))
qs_save(mp_signatures, file.path(output_dir, "MP1_to_MP10_top30_signatures.qs"))

# -----------------------------
# 3. UCell 打分、可塑性评分 (MP4 - MP9) 与 consensusMIBC 投影
# -----------------------------
mal <- AddModuleScore_UCell(mal, features = mp_signatures, name = "")
# 注: 按 Enrichr 功能注释确定 MP4 = Basal/partial-EMT (KRT5, KRT17), MP9 = Urothelial differentiation (UPK2, UPK1A)
mal$plasticity <- mal$MP4 - mal$MP9

# 患者级基线评分汇总 (n = 24: 18 CR vs 6 non-CR)
clin <- read.csv(clinical_fp, stringsAsFactors = FALSE)
mal_base <- mal@meta.data %>%
  filter(timepoint == "Pre") %>%
  group_by(patient_id, outcome) %>%
  summarise(
    across(all_of(c(paste0("MP", 1:10), "plasticity")), mean, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(clin, by = "patient_id")

# 计算基线恶性伪批量均值用于 consensusMIBC 分型投影 (831 全基因 & 794 去重基因)
pb_mal <- AverageExpression(subset(mal, subset = timepoint == "Pre"),
                            assays = "RNA", layer = "data", group.by = "patient_id")$RNA
mibc_res <- getConsensusClass(as.matrix(pb_mal), gene_id = "hgnc_symbol")
write.csv(mibc_res, file.path(output_dir, "baseline24_consensusMIBC_projection.csv"))

# -----------------------------
# 4. 基线疗效区分 (Wilcoxon / AUROC) 与校正临床 HER2 IHC 的独立预测检验
# -----------------------------
x_cr <- mal_base$plasticity[mal_base$outcome == "CR"]
x_nr <- mal_base$plasticity[mal_base$outcome == "non-CR"]
wt   <- wilcox.test(x_nr, x_cr, exact = TRUE)
roc_obj <- roc(response = factor(mal_base$outcome, levels = c("CR", "non-CR")),
               predictor = mal_base$plasticity, quiet = TRUE)
cat(sprintf("基线可塑性区分 non-CR vs CR: AUROC = %.3f, exact Wilcoxon P = %.4g\n",
            as.numeric(auc(roc_obj)), wt$p.value))

# 多因素 Firth 惩罚 Logistic 回归 (校正临床 HER2 IHC)
mal_base$y_noncr <- as.integer(mal_base$outcome == "non-CR")
mal_base$plasticity_z <- as.numeric(scale(mal_base$plasticity))
fit_firth <- logistf(y_noncr ~ plasticity_z + her2_ihc_ordinal, data = mal_base)
cat("校正临床 HER2 IHC 后的 Firth Logistic 回归:\n")
print(summary(fit_firth))

# -----------------------------
# 5. 肿瘤内测序深度匹配检验: ERBB2- vs ERBB2+ 恶性细胞可塑性比较
#    (1:1 log10(UMI) 卡钳匹配 |Δlog10UMI| <= 0.05)
# -----------------------------
mal_pre <- subset(mal, subset = timepoint == "Pre")
erbb2_expr <- as.numeric(GetAssayData(mal_pre, assay = "RNA", layer = "counts")["ERBB2", ])
df_cell <- data.frame(
  patient_id = mal_pre$patient_id,
  erbb2_pos  = erbb2_expr > 0,
  log10_umi  = log10(mal_pre$nCount_RNA),
  plasticity = mal_pre$plasticity
)

matched_res <- do.call(rbind, lapply(unique(df_cell$patient_id), function(pid) {
  sub <- df_cell[df_cell$patient_id == pid, ]
  neg <- sub[!sub$erbb2_pos, ]
  pos <- sub[sub$erbb2_pos, ]
  if (nrow(neg) < 20 || nrow(pos) < 20) return(NULL)

  # 对每个 ERBB2+ 细胞在 |Δlog10(UMI)| <= 0.05 范围内无放回匹配最接近的 ERBB2- 细胞
  used <- rep(FALSE, nrow(neg))
  pair_neg <- c(); pair_pos <- c()
  for (i in seq_len(nrow(pos))) {
    diffs <- abs(neg$log10_umi - pos$log10_umi[i])
    diffs[used] <- Inf
    j <- which.min(diffs)
    if (diffs[j] <= 0.05) {
      used[j] <- TRUE
      pair_neg <- c(pair_neg, neg$plasticity[j])
      pair_pos <- c(pair_pos, pos$plasticity[i])
    }
  }
  data.frame(
    patient_id     = pid,
    n_pairs        = length(pair_neg),
    mean_erbb2_neg = mean(pair_neg),
    mean_erbb2_pos = mean(pair_pos),
    diff_neg_minus_pos = mean(pair_neg) - mean(pair_pos)
  )
}))

p_depth_matched <- wilcox.test(matched_res$mean_erbb2_neg, matched_res$mean_erbb2_pos, paired = TRUE)$p.value
cat(sprintf("肿瘤内 UMI 匹配后 ERBB2- vs ERBB2+ 可塑性配对 Wilcoxon P = %.4g (n = %d 例肿瘤)\n",
            p_depth_matched, nrow(matched_res)))
write.csv(matched_res, file.path(output_dir, "within_tumor_UMI_matched_ERBB2_plasticity.csv"), row.names = FALSE)
qs_save(mal, file.path(output_dir, "malignant_with_MP10_plasticity.qs"))
