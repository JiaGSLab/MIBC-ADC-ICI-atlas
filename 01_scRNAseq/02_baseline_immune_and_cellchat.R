#!/usr/bin/env Rscript

# ============================================================
# 02_baseline_immune_and_cellchat.R
# 细胞比例 R_o/e、基线患者级免疫检验 (Wilcoxon/Brunner-Munzel/CLR-Welch)、
# T/NK 16 亚群 ProjecTILs + UCell 功能评分、亚群共现网络与 CellChat 通讯分析
# 对应论文: Results 1–2, Fig. 1g, Supplementary Fig. 1d,g, Supplementary Fig. 2a–g
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Harmony)
  library(UCell)
  library(ProjecTILs)
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(brunnermunzel)
  library(qs2)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
seu_fp          <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
tnk_markers_fp  <- "data/signatures/Table_S4_T_NK_20_functional_modules.csv"  # 20 个 T/NK 功能基因集
projectils_ref  <- "data/reference/CD8T_human_ref_v1.rds"                    # ProjecTILs 人类参考图谱
output_dir      <- "results/01_scRNAseq/immune_and_cellchat"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 1. 读取单核对象并计算 4 组 (Pre/Post × CR/non-CR) R_o/e 富集度
# -----------------------------
seu  <- qs_read(seu_fp)
meta <- seu@meta.data
meta$group_4 <- paste0(meta$timepoint, "_", meta$outcome)

# 计算卡方期望比 R_o/e = Observed / Expected (用于描述性热图展示，不作患者级显著性推断)
calc_roe <- function(cluster_vec, group_vec) {
  tab <- table(cluster_vec, group_vec)
  chi <- suppressWarnings(chisq.test(tab))
  roe <- tab / chi$expected
  return(as.data.frame.matrix(roe))
}

roe_55 <- calc_roe(meta$subcluster, meta$group_4)
write.csv(roe_55, file.path(output_dir, "subtype55_RoE_4groups.csv"))

# -----------------------------
# 2. 严格患者级基线比例检验 (n = 24: 18 CR vs 6 non-CR)
#    核心原则: 先按患者聚合为一个比例值，再做精确 Wilcoxon + 敏感性检验，杜绝单细胞伪重复
# -----------------------------
test_patient_proportions <- function(meta_df, feature_col, parent_col = NULL) {
  base_df <- meta_df %>% filter(timepoint == "Pre")

  # 若指定父谱系 (如在 T/NK 内部算 16 亚群占比)，先以父谱系为分母
  if (is.null(parent_col)) {
    prop_df <- base_df %>%
      count(patient_id, outcome, feat = .data[[feature_col]], name = "n") %>%
      group_by(patient_id, outcome) %>%
      mutate(prop = n / sum(n)) %>%
      ungroup()
  } else {
    prop_df <- base_df %>%
      count(patient_id, outcome, parent = .data[[parent_col]], feat = .data[[feature_col]], name = "n") %>%
      group_by(patient_id, outcome, parent) %>%
      mutate(prop = n / sum(n)) %>%
      ungroup()
  }

  # 补全某患者缺失的 0 比例亚群，并计算 CLR 变换 (加极小伪计数 1e-5 防止 log(0))
  wide_mat <- prop_df %>%
    select(patient_id, outcome, feat, prop) %>%
    pivot_wider(names_from = feat, values_from = prop, values_fill = 0)

  feat_names <- setdiff(colnames(wide_mat), c("patient_id", "outcome"))
  mat        <- as.matrix(wide_mat[, feat_names, drop = FALSE])
  log_mat    <- log(mat + 1e-5)
  clr_mat    <- log_mat - rowMeans(log_mat)

  res_list <- lapply(seq_along(feat_names), function(j) {
    fn <- feat_names[j]
    x_cr  <- mat[wide_mat$outcome == "CR", j]
    x_nr  <- mat[wide_mat$outcome == "non-CR", j]
    c_cr  <- clr_mat[wide_mat$outcome == "CR", j]
    c_nr  <- clr_mat[wide_mat$outcome == "non-CR", j]

    # 1) 主检验: 双侧精确 Wilcoxon 秩和检验
    p_wilcox <- wilcox.test(x_nr, x_cr, exact = TRUE)$p.value
    # 2) 敏感性检验 A: Brunner-Munzel (适应 18 vs 6 不均衡样本与异方差)
    p_bm     <- tryCatch(brunnermunzel.test(x_nr, x_cr)$p.value, error = function(e) NA_real_)
    # 3) 敏感性检验 B: CLR-Welch t 检验 (消除成分数据闭合效应)
    p_clr    <- tryCatch(t.test(c_nr, c_cr, var.equal = FALSE)$p.value, error = function(e) NA_real_)

    data.frame(
      feature       = fn,
      median_CR     = median(x_cr),
      median_nonCR  = median(x_nr),
      p_wilcox      = p_wilcox,
      p_brunner_mun = p_bm,
      p_clr_welch   = p_clr
    )
  })

  out <- do.call(rbind, res_list)
  out$fdr_wilcox <- p.adjust(out$p_wilcox, method = "BH")
  out$fdr_bm     <- p.adjust(out$p_brunner_mun, method = "BH")
  out$fdr_clr    <- p.adjust(out$p_clr_welch, method = "BH")
  return(out[order(out$p_wilcox), ])
}

res_major8 <- test_patient_proportions(meta, feature_col = "compartment")
res_sub55  <- test_patient_proportions(meta, feature_col = "subcluster")
write.csv(res_major8, file.path(output_dir, "baseline_major8_patient_stats.csv"), row.names = FALSE)
write.csv(res_sub55,  file.path(output_dir, "baseline_subtype55_patient_stats.csv"), row.names = FALSE)

# -----------------------------
# 3. T/NK 细胞亚群精细分析 (35,575 核, 16 亚群): ProjecTILs + UCell 20 模块
# -----------------------------
tnk <- subset(seu, subset = compartment == "T_NK")
tnk <- NormalizeData(tnk)
tnk <- FindVariableFeatures(tnk, nfeatures = 2000)
tnk <- ScaleData(tnk, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt"))
tnk <- RunPCA(tnk, npcs = 30, verbose = FALSE)
tnk <- RunHarmony(tnk, group.by.vars = "patient_id", dims.use = 1:30, verbose = FALSE)
tnk <- RunUMAP(tnk, reduction = "harmony", dims = 1:30)

# 3.1 ProjecTILs 参考图谱投影验证 (尤其核验 t05_CD8_HAVCR2 为终末耗竭态)
if (file.exists(projectils_ref)) {
  ref_atlas <- readRDS(projectils_ref)
  tnk_cd8   <- subset(tnk, subset = grepl("^t0[1-7]_CD8", subcluster))
  tnk_cd8   <- make.projection(tnk_cd8, ref = ref_atlas)
  tnk_cd8   <- cellstate.predict(ref = ref_atlas, query = tnk_cd8)
  write.csv(table(tnk_cd8$subcluster, tnk_cd8$functional.cluster),
            file.path(output_dir, "CD8_ProjecTILs_confusion_matrix.csv"))
}

# 3.2 UCell 计算 20 个 T/NK 功能评分并做基线患者级检验
sig_tbl  <- read.csv(tnk_markers_fp, stringsAsFactors = FALSE)
sig_list <- split(sig_tbl$gene, sig_tbl$module)
tnk      <- AddModuleScore_UCell(tnk, features = sig_list, name = "")

res_tnk16 <- test_patient_proportions(tnk@meta.data, feature_col = "subcluster")
write.csv(res_tnk16, file.path(output_dir, "baseline_TNK16_patient_stats.csv"), row.names = FALSE)

# 聚合所有 CD8+ T 细胞及各亚群的基线功能模块得分 (每个患者取均值再比较 CR vs non-CR)
mod_names <- names(sig_list)
cd8_base  <- tnk@meta.data %>%
  filter(timepoint == "Pre", grepl("^t0[1-7]_CD8", subcluster)) %>%
  group_by(patient_id, outcome) %>%
  summarise(across(all_of(mod_names), mean, na.rm = TRUE), .groups = "drop")

cd8_mod_stats <- do.call(rbind, lapply(mod_names, function(m) {
  x_cr <- cd8_base[[m]][cd8_base$outcome == "CR"]
  x_nr <- cd8_base[[m]][cd8_base$outcome == "non-CR"]
  data.frame(module = m, median_CR = median(x_cr), median_nonCR = median(x_nr),
             p_wilcox = wilcox.test(x_nr, x_cr, exact = TRUE)$p.value)
}))
cd8_mod_stats$fdr <- p.adjust(cd8_mod_stats$p_wilcox, method = "BH")
write.csv(cd8_mod_stats, file.path(output_dir, "baseline_CD8_UCell_module_stats.csv"), row.names = FALSE)

# -----------------------------
# 4. 33 例活检微环境亚群共现网络 (父谱系内频率 Spearman 相关性)
# -----------------------------
tme_meta <- meta %>% filter(!compartment %in% c("Malignant", "Epithelial"))
tme_freq <- tme_meta %>%
  count(sample_id, compartment, subcluster, name = "n") %>%
  group_by(sample_id, compartment) %>%
  mutate(freq_within_lineage = n / sum(n)) %>%
  ungroup() %>%
  select(sample_id, subcluster, freq_within_lineage) %>%
  pivot_wider(names_from = subcluster, values_from = freq_within_lineage, values_fill = 0)

freq_mat <- as.matrix(tme_freq[, -1])
target_col <- "t05_CD8_HAVCR2"
cooccur_df <- do.call(rbind, lapply(setdiff(colnames(freq_mat), target_col), function(partner) {
  ct <- suppressWarnings(cor.test(freq_mat[, target_col], freq_mat[, partner], method = "spearman"))
  data.frame(partner = partner, spearman_rho = unname(ct$estimate), p_val = ct$p.value)
}))
cooccur_df$fdr <- p.adjust(cooccur_df$p_val, method = "BH")
cooccur_df     <- cooccur_df[order(-abs(cooccur_df$spearman_rho)), ]
write.csv(cooccur_df, file.path(output_dir, "t05_CD8_HAVCR2_cooccurrence_33biopsies.csv"), row.names = FALSE)

# -----------------------------
# 5. CellChat 细胞间通讯推断 (基线 non-CR vs CR 指向 t05_CD8_HAVCR2 的抑制信号)
# -----------------------------
run_cellchat_group <- function(obj_sub, group_label) {
  cc <- createCellChat(object = obj_sub, group.by = "subcluster", assay = "RNA")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  qs_save(cc, file.path(output_dir, paste0("cellchat_", group_label, ".qs")))
  return(cc)
}

seu_pre <- subset(seu, subset = timepoint == "Pre")
cc_cr   <- run_cellchat_group(subset(seu_pre, subset = outcome == "CR"),     "Pre_CR")
cc_nr   <- run_cellchat_group(subset(seu_pre, subset = outcome == "non-CR"), "Pre_nonCR")

# 提取指向 t05_CD8_HAVCR2 的基质、内皮与髓系配受体对概率差 (non-CR minus CR)
df_cr <- subsetCommunication(cc_cr, targets.use = "t05_CD8_HAVCR2") %>%
  select(source, target, interaction_name, prob_CR = prob, pval_CR = pval)
df_nr <- subsetCommunication(cc_nr, targets.use = "t05_CD8_HAVCR2") %>%
  select(source, target, interaction_name, prob_nonCR = prob, pval_nonCR = pval)

cc_diff <- full_join(df_nr, df_cr, by = c("source", "target", "interaction_name")) %>%
  mutate(
    prob_nonCR = replace_na(prob_nonCR, 0),
    prob_CR    = replace_na(prob_CR, 0),
    delta_prob = prob_nonCR - prob_CR,
    max_prob   = pmax(prob_nonCR, prob_CR)
  ) %>%
  arrange(desc(delta_prob))

write.csv(cc_diff, file.path(output_dir, "cellchat_to_t05_CD8_HAVCR2_nonCR_vs_CR.csv"), row.names = FALSE)
cat("基线免疫统计、T/NK 功能评分与 CellChat 通讯分析全部完成！\n")
