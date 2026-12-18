#!/usr/bin/env Rscript

# ==============================================================================
# 02_emt_qpcr_and_cck8_ic50.R
# In vitro EMT induction qRT-PCR and disitamab vedotin CCK-8 dose-response
# fitting in RT4 and T24 bladder cancer cell lines.
# Figures: Fig. 2i-k
# ==============================================================================

suppressPackageStartupMessages({
  library(drc)
  library(dplyr)
})

# ------------------------------------------------------------------------------
# 0. Input paths and parameters
# ------------------------------------------------------------------------------
qpcr_fp    <- "data/in_vitro/EMT_72h_qPCR_Ct_values.csv"      # qRT-PCR Ct values (cell_line, condition, replicate, gene, Ct)
cck8_fp    <- "data/in_vitro/HER2ADC_72h_CCK8_viability.csv"  # CCK-8 viability data (cell_line, condition, replicate, conc_ug_ml, viability_pct)
output_dir <- "results/02_mIF_and_InVitro/in_vitro_stats"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

target_genes <- c("CDH1", "CDH2", "VIM", "ERBB2")
ref_gene     <- "GAPDH"

standardise_condition <- function(x) {
  x_clean <- trimws(as.character(x))
  ifelse(tolower(x_clean) %in% c("control", "ctrl", "vehicle", "veh"), "Control", x_clean)
}

# ------------------------------------------------------------------------------
# 1. qRT-PCR relative expression analysis (Fig. 2j)
# ------------------------------------------------------------------------------
qpcr <- read.csv(qpcr_fp, stringsAsFactors = FALSE)
qpcr$condition <- standardise_condition(qpcr$condition)

ref_ct <- qpcr %>%
  filter(gene == ref_gene) %>%
  select(cell_line, condition, replicate, ct_ref = Ct)

qpcr_norm <- qpcr %>%
  filter(gene %in% target_genes) %>%
  left_join(ref_ct, by = c("cell_line", "condition", "replicate")) %>%
  mutate(delta_ct = Ct - ct_ref)

ctrl_base <- qpcr_norm %>%
  filter(condition == "Control") %>%
  group_by(cell_line, gene) %>%
  summarise(mean_ctrl_dct = mean(delta_ct), .groups = "drop")

qpcr_norm <- qpcr_norm %>%
  left_join(ctrl_base, by = c("cell_line", "gene")) %>%
  mutate(
    ddct     = delta_ct - mean_ctrl_dct,
    rel_expr = 2^(-ddct)
  )

qpcr_stats <- qpcr_norm %>%
  group_by(cell_line, gene) %>%
  summarise(
    mean_ctrl = mean(rel_expr[condition == "Control"]),
    sd_ctrl   = sd(rel_expr[condition == "Control"]),
    mean_emt  = mean(rel_expr[condition == "EMT"]),
    sd_emt    = sd(rel_expr[condition == "EMT"]),
    pct_diff  = 100 * (mean_emt - mean_ctrl) / mean_ctrl,
    p_ttest   = t.test(rel_expr[condition == "EMT"],
                       rel_expr[condition == "Control"],
                       var.equal = TRUE)$p.value,
    .groups   = "drop"
  )

write.csv(qpcr_stats, file.path(output_dir, "EMT_qPCR_relative_expression_stats.csv"), row.names = FALSE)
cat("72 h EMT induction qRT-PCR summary:\n")
print(qpcr_stats)

# ------------------------------------------------------------------------------
# 2. CCK-8 dose-response curve fitting and IC50 comparison (Fig. 2k)
# ------------------------------------------------------------------------------
cck8 <- read.csv(cck8_fp, stringsAsFactors = FALSE)
cck8$condition <- standardise_condition(cck8$condition)

ic50_rows <- list()
for (cl in unique(cck8$cell_line)) {
  for (cond in c("Control", "EMT")) {
    reps <- sort(unique(cck8$replicate[cck8$cell_line == cl & cck8$condition == cond]))
    for (rep_i in reps) {
      sub <- cck8 %>% filter(cell_line == cl, condition == cond, replicate == rep_i)
      fit <- drm(viability_pct ~ conc_ug_ml, data = sub, fct = LL.3())
      cf  <- coef(fit)
      b_slope <- unname(cf[grep("^b:", names(cf))])
      d_upper <- unname(cf[grep("^d:", names(cf))])
      e_ec50  <- unname(cf[grep("^e:", names(cf))])

      ic50_abs <- if (is.finite(d_upper) && d_upper > 50 && is.finite(b_slope) && b_slope > 0) {
        e_ec50 * ((d_upper / 50.0) - 1.0)^(1.0 / b_slope)
      } else {
        NA_real_
      }

      ic50_rows[[paste(cl, cond, rep_i, sep = "_")]] <- data.frame(
        cell_line        = cl,
        condition        = cond,
        replicate        = rep_i,
        hill_slope_b     = b_slope,
        upper_asymp_d    = d_upper,
        ic50_abs50_ug_ml = ic50_abs,
        stringsAsFactors = FALSE
      )
    }
  }
}

ic50_df <- do.call(rbind, ic50_rows)
write.csv(ic50_df, file.path(output_dir, "HER2ADC_CCK8_replicate_IC50.csv"), row.names = FALSE)

ic50_summary <- ic50_df %>%
  group_by(cell_line) %>%
  summarise(
    ic50_abs_ctrl_mean = mean(ic50_abs50_ug_ml[condition == "Control"], na.rm = TRUE),
    ic50_abs_ctrl_sd   = sd(ic50_abs50_ug_ml[condition == "Control"], na.rm = TRUE),
    ic50_abs_emt_mean  = mean(ic50_abs50_ug_ml[condition == "EMT"], na.rm = TRUE),
    ic50_abs_emt_sd    = sd(ic50_abs50_ug_ml[condition == "EMT"], na.rm = TRUE),
    fold_change_abs50  = ic50_abs_emt_mean / ic50_abs_ctrl_mean,
    p_ttest_abs50      = t.test(ic50_abs50_ug_ml[condition == "EMT"],
                                ic50_abs50_ug_ml[condition == "Control"],
                                var.equal = TRUE)$p.value,
    .groups            = "drop"
  )

write.csv(ic50_summary, file.path(output_dir, "HER2ADC_CCK8_IC50_comparison.csv"), row.names = FALSE)
cat("\n72 h disitamab vedotin CCK-8 IC50 summary:\n")
print(ic50_summary)
