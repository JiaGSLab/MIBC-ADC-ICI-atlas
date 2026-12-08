#!/usr/bin/env Rscript

# ============================================================
# 04_plasticity_deg_and_rtk_screen.R
# 患者内高低可塑性配对 edgeR 差异表达 (不按疗效分组，无偏锁定 IGF1R) +
# 23 个人类受体酪氨酸激酶 (RTK) 临床筛选 + 经典 ADC 耐药基因检验 + TME 正交性分析
# 对应论文: Results 3–4, Fig. 3d–f, Supplementary Fig. 3e,g, Supplementary Fig. 5a
# Author: Wenhui Chen
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(qs2)
})

set.seed(123)

# -----------------------------
# 0. 路径与参数设置
# -----------------------------
mal_fp     <- "results/01_scRNAseq/malignant_plasticity/malignant_with_MP10_plasticity.qs"
seu_fp     <- "results/01_scRNAseq/seu_final_annotated_368390.qs"
output_dir <- "results/01_scRNAseq/igf1r_and_rtk_screen"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 全队列统一可塑性中位数阈值 (MP4 - MP9 = -0.400)，保证全部 24 例患者每侧 >= 20 个细胞
plasticity_cutoff <- -0.400
min_cells_side    <- 20

# 23 个在恶性细胞中稳健表达 (>=10% 检出率) 的人类受体酪氨酸激酶 (RTK)
expressed_rtks <- c(
  "IGF1R", "INSR", "ERBB2", "ERBB3", "EGFR", "FGFR3", "FGFR2", "FGFR1",
  "MET", "EPHA2", "EPHB2", "EPHB3", "EPHB4", "EPHB6", "RON", "MST1R",
  "DDR1", "RYK", "ROR1", "PTK7", "TYRO3", "AXL", "MERTK"
)

# 经典 ADC 旁路耐药相关基因 (替代靶点、溶酶体酶切、外排泵)
adc_escape_genes <- c("IGF1R", "INSR", "ERBB2", "NECTIN4", "TACSTD2", "CTSB", "ABCB1", "ABCG2")

# -----------------------------
# 1. 患者内高低可塑性配对 edgeR v4 差异表达 (n = 24 例基线肿瘤)
# -----------------------------
mal     <- qs_read(mal_fp)
mal_pre <- subset(mal, subset = timepoint == "Pre")

mal_pre$plast_state <- ifelse(mal_pre$plasticity >= plasticity_cutoff, "High", "Low")
cnt_mat <- GetAssayData(mal_pre, assay = "RNA", layer = "counts")

# 过滤在 >=50% 肿瘤中且 >=1% 恶性细胞表达的基因 (共 12,214 基因)
pts <- sort(unique(mal_pre$patient_id))
det_frac <- sapply(pts, function(p) {
  idx <- which(mal_pre$patient_id == p)
  rowMeans(cnt_mat[, idx, drop = FALSE] > 0) >= 0.01
})
keep_genes <- rowMeans(det_frac) >= 0.50
cnt_use    <- cnt_mat[keep_genes, , drop = FALSE]
cat("进入患者内配对 edgeR 的基因数:", nrow(cnt_use), "\n")

# 构建 24 患者 × (Low / High) = 48 个伪批量样本
pb_list  <- list()
meta_pb  <- list()
for (p in pts) {
  for (st in c("Low", "High")) {
    idx <- which(mal_pre$patient_id == p & mal_pre$plast_state == st)
    stopifnot(length(idx) >= min_cells_side)
    key <- paste0(p, "_", st)
    pb_list[[key]] <- Matrix::rowSums(cnt_use[, idx, drop = FALSE])
    meta_pb[[key]] <- data.frame(sample = key, patient_id = p, state = st)
  }
}

pb_mat   <- do.call(cbind, pb_list)
pb_meta  <- do.call(rbind, meta_pb)
pb_meta$patient_id <- factor(pb_meta$patient_id)
pb_meta$state      <- factor(pb_meta$state, levels = c("Low", "High"))

# edgeR 拟似然模型: ~ patient_id + state (严格控制患者个体差异)
y <- DGEList(counts = pb_mat)
y <- calcNormFactors(y)
design <- model.matrix(~ patient_id + state, data = pb_meta)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "stateHigh")

deg_paired <- topTags(qlf, n = Inf)$table
deg_paired$gene <- rownames(deg_paired)
write.csv(deg_paired, file.path(output_dir, "within_patient_High_vs_Low_plasticity_edgeR.csv"), row.names = FALSE)

cat("患者内配对 edgeR 关键基因结果:\n")
print(deg_paired[deg_paired$gene %in% c("IGF1R", "ERBB2", "ERBB3", "INSR"),
                 c("gene", "logFC", "PValue", "FDR")])

# 提取患者级配对 log2(CPM + 1) IGF1R 表达并做双侧配对 Wilcoxon 检验
log_cpm <- cpm(y, log = TRUE, prior.count = 1)
igf1r_pair <- data.frame(
  patient_id = pts,
  Low  = as.numeric(log_cpm["IGF1R", paste0(pts, "_Low")]),
  High = as.numeric(log_cpm["IGF1R", paste0(pts, "_High")])
)
cat(sprintf("IGF1R 高 vs 低可塑性中位 log2(CPM+1): %.2f -> %.2f, 抬升比例 %d/%d, 配对 P = %.4g\n",
            median(igf1r_pair$Low), median(igf1r_pair$High),
            sum(igf1r_pair$High > igf1r_pair$Low), nrow(igf1r_pair),
            wilcox.test(igf1r_pair$High, igf1r_pair$Low, paired = TRUE)$p.value))
write.csv(igf1r_pair, file.path(output_dir, "within_patient_IGF1R_paired_logCPM.csv"), row.names = FALSE)

# -----------------------------
# 2. 基线临床 non-CR vs CR 伪批量检验 (23 RTK 筛选 + 经典 ADC 耐药基因)
# -----------------------------
pb_pt_mat <- sapply(pts, function(p) {
  idx <- which(mal_pre$patient_id == p)
  Matrix::rowSums(cnt_use[, idx, drop = FALSE])
})
pt_outcome <- mal_pre@meta.data %>%
  distinct(patient_id, outcome) %>%
  arrange(match(patient_id, pts))

y_clin <- DGEList(counts = pb_pt_mat)
y_clin <- calcNormFactors(y_clin)
des_clin <- model.matrix(~ factor(pt_outcome$outcome, levels = c("CR", "non-CR")))
y_clin <- estimateDisp(y_clin, des_clin)
fit_clin <- glmQLFit(y_clin, des_clin)
qlf_clin <- glmQLFTest(fit_clin, coef = 2)

deg_clin <- topTags(qlf_clin, n = Inf)$table
deg_clin$gene <- rownames(deg_clin)

# 23 个表达 RTK 家族内 BH-FDR 校正
rtk_res <- deg_clin %>%
  filter(gene %in% expressed_rtks) %>%
  mutate(FDR_rtk_family = p.adjust(PValue, method = "BH")) %>%
  arrange(PValue)
write.csv(rtk_res, file.path(output_dir, "clinical_nonCR_vs_CR_23RTK_screen.csv"), row.names = FALSE)

# 经典 ADC 替代靶点/酶切/外排泵 log2FC 与 95% CI
adc_res <- deg_clin %>% filter(gene %in% adc_escape_genes)
write.csv(adc_res, file.path(output_dir, "clinical_nonCR_vs_CR_ADC_escape_genes.csv"), row.names = FALSE)

# -----------------------------
# 3. 恶性元程序 (MP1–MP10 & plasticity) 与微环境亚群占比的正交性检验
# -----------------------------
seu <- qs_read(seu_fp)
tme_pre <- seu@meta.data %>%
  filter(timepoint == "Pre", !compartment %in% c("Malignant", "Epithelial")) %>%
  count(patient_id, compartment, subcluster, name = "n") %>%
  group_by(patient_id, compartment) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup() %>%
  select(patient_id, subcluster, freq) %>%
  pivot_wider(names_from = subcluster, values_from = freq, values_fill = 0)

mp_pre <- mal_pre@meta.data %>%
  group_by(patient_id) %>%
  summarise(across(all_of(c(paste0("MP", 1:10), "plasticity")), mean, na.rm = TRUE), .groups = "drop")

merged_ortho <- inner_join(mp_pre, tme_pre, by = "patient_id")
mp_cols  <- c(paste0("MP", 1:10), "plasticity")
tme_cols <- setdiff(colnames(tme_pre), "patient_id")

ortho_rows <- list()
for (mp in mp_cols) {
  p_vec <- c(); rho_vec <- c()
  for (tc in tme_cols) {
    ct <- suppressWarnings(cor.test(merged_ortho[[mp]], merged_ortho[[tc]], method = "spearman"))
    rho_vec <- c(rho_vec, unname(ct$estimate))
    p_vec   <- c(p_vec, ct$p.value)
  }
  ortho_rows[[mp]] <- data.frame(
    program      = mp,
    tme_subtype  = tme_cols,
    spearman_rho = rho_vec,
    p_val        = p_vec,
    q_val        = p.adjust(p_vec, method = "BH")
  )
}
ortho_df <- do.call(rbind, ortho_rows)
write.csv(ortho_df, file.path(output_dir, "malignant_MP_vs_TME_orthogonality_Spearman.csv"), row.names = FALSE)
cat("IGF1R 靶点发现、RTK 筛选与微环境正交性检验全部完成！\n")
