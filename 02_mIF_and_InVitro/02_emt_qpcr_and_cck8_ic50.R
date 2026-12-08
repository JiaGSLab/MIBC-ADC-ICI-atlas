#!/usr/bin/env Rscript

# ============================================================
# 02_emt_qpcr_and_cck8_ic50.R
# 人膀胱癌细胞系 (T24, RT4) 72 h EMT 诱导 qRT-PCR (2^-ΔΔCt) 与
# 72 h HER2-ADC (维迪西妥单抗) CCK-8 药敏三参数 Hill 曲线及 IC50 检验
# 对应论文: Results 3, Fig. 2i–k
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(drc)
  library(dplyr)
  library(tidyr)
})

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
qpcr_fp    <- "data/in_vitro/EMT_72h_qPCR_Ct_values.csv"      # 列: cell_line, condition, replicate, gene, Ct
cck8_fp    <- "data/in_vitro/HER2ADC_72h_CCK8_viability.csv"  # 列: cell_line, condition, replicate, conc_ug_ml, viability_pct
output_dir <- "results/02_mIF_and_InVitro/in_vitro_stats"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

target_genes <- c("CDH1", "CDH2", "VIM", "ERBB2")
ref_gene     <- "GAPDH"

# -----------------------------
# 1. qRT-PCR 2^-ΔΔCt 计算与双侧 Student's t 检验
# -----------------------------
qpcr <- read.csv(qpcr_fp, stringsAsFactors = FALSE)

# 按每个生物学重复扣除内参 GAPDH 得 ΔCt
ref_ct <- qpcr %>%
  filter(gene == ref_gene) %>%
  select(cell_line, condition, replicate, ct_ref = Ct)

qpcr_norm <- qpcr %>%
  filter(gene %in% target_genes) %>%
  left_join(ref_ct, by = c("cell_line", "condition", "replicate")) %>%
  mutate(delta_ct = Ct - ct_ref)

# 以各自细胞系 Vehicle 对照组平均 ΔCt 作为基准计算相对表达量 2^-ΔΔCt
veh_base <- qpcr_norm %>%
  filter(condition == "Vehicle") %>%
  group_by(cell_line, gene) %>%
  summarise(mean_veh_dct = mean(delta_ct), .groups = "drop")

qpcr_norm <- qpcr_norm %>%
  left_join(veh_base, by = c("cell_line", "gene")) %>%
  mutate(
    ddct     = delta_ct - mean_veh_dct,
    rel_expr = 2^(-ddct)
  )

qpcr_stats <- qpcr_norm %>%
  group_by(cell_line, gene) %>%
  summarise(
    mean_veh = mean(rel_expr[condition == "Vehicle"]),
    sd_veh   = sd(rel_expr[condition == "Vehicle"]),
    mean_emt = mean(rel_expr[condition == "EMT"]),
    sd_emt   = sd(rel_expr[condition == "EMT"]),
    p_ttest  = t.test(rel_expr[condition == "EMT"],
                      rel_expr[condition == "Vehicle"],
                      var.equal = TRUE)$p.value,
    .groups  = "drop"
  )

write.csv(qpcr_stats, file.path(output_dir, "EMT_qPCR_relative_expression_stats.csv"), row.names = FALSE)
cat("72 h EMT 诱导 qRT-PCR 汇总:\n")
print(qpcr_stats)

# -----------------------------
# 2. CCK-8 剂量-反应曲线拟合 (下渐近线约束为 0 的三参数 Hill 模型 LL.3)
# -----------------------------
cck8 <- read.csv(cck8_fp, stringsAsFactors = FALSE)

# 逐生物学重复 (n = 3) 拟合三参数 Logistic Hill 曲线并提取 IC50
ic50_rows <- list()
for (cl in unique(cck8$cell_line)) {
  for (cond in c("Vehicle", "EMT")) {
    for (rep_i in sort(unique(cck8$replicate))) {
      sub <- cck8 %>% filter(cell_line == cl, condition == cond, replicate == rep_i)
      fit <- drm(viability_pct ~ conc_ug_ml, data = sub, fct = LL.3())
      # 提取拟合参数: e 即为 IC50 (相对 50% 抑制浓度)
      ic50_val <- as.numeric(ED(fit, 50, display = FALSE)[1, "Estimate"])
      ic50_rows[[paste(cl, cond, rep_i, sep = "_")]] <- data.frame(
        cell_line = cl,
        condition = cond,
        replicate = rep_i,
        ic50_ug_ml = ic50_val
      )
    }
  }
}

ic50_df <- do.call(rbind, ic50_rows)
write.csv(ic50_df, file.path(output_dir, "HER2ADC_CCK8_replicate_IC50.csv"), row.names = FALSE)

# 比较每个细胞系 EMT vs Vehicle 的 IC50 变化倍数与双侧 Student's t 检验
ic50_summary <- ic50_df %>%
  group_by(cell_line) %>%
  summarise(
    ic50_veh_mean = mean(ic50_ug_ml[condition == "Vehicle"]),
    ic50_veh_sd   = sd(ic50_ug_ml[condition == "Vehicle"]),
    ic50_emt_mean = mean(ic50_ug_ml[condition == "EMT"]),
    ic50_emt_sd   = sd(ic50_ug_ml[condition == "EMT"]),
    fold_change   = ic50_emt_mean / ic50_veh_mean,
    p_ttest       = t.test(ic50_ug_ml[condition == "EMT"],
                           ic50_ug_ml[condition == "Vehicle"],
                           var.equal = TRUE)$p.value,
    .groups       = "drop"
  )

write.csv(ic50_summary, file.path(output_dir, "HER2ADC_CCK8_IC50_comparison.csv"), row.names = FALSE)
cat("\n72 h HER2-ADC CCK-8 IC50 比较结果:\n")
print(ic50_summary)
