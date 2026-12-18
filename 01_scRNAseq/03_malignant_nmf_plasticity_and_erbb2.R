#!/usr/bin/env Rscript

# ==============================================================================
# 03_malignant_nmf_plasticity_and_erbb2.R
# Malignant consensus NMF metaprogramme discovery (MP1-MP10), plasticity scoring,
# consensusMIBC projection, and ERBB2 expression association analyses.
# Figures: Fig. 2a-d; Supplementary Fig. 3a-f
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(NMF)
  library(UCell)
  library(consensusMIBC)
  library(enrichR)
  library(coin)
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

# ------------------------------------------------------------------------------
# 0. Input paths and parameters
# ------------------------------------------------------------------------------
seu_fp        <- "results/01_scRNAseq/seu_final_annotated_368390.qs"   # Annotated single-nucleus Seurat object
clinical_fp   <- "data/clinical/Table_S1_patient_clinical.csv"         # Patient clinical metadata (Supplementary Table 1)
output_dir    <- "results/01_scRNAseq/malignant_plasticity"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

nmf_ranks     <- 4:9
min_mal_cells <- 200
jaccard_cut   <- 0.35
top_n_genes   <- 30
n_mps         <- 10
n_workers     <- 12

# ------------------------------------------------------------------------------
# 1. Per-sample sparse NMF on malignant nuclei
# ------------------------------------------------------------------------------
seu <- qs_read(seu_fp)
mal <- subset(seu, subset = compartment == "Malignant")

obj_list <- SplitObject(mal, split.by = "sample_id")
obj_list <- obj_list[sapply(obj_list, ncol) > min_mal_cells]
cat("Biopsies with >", min_mal_cells, "malignant nuclei:", length(obj_list), "\n")

nmf_worker <- function(obj, ranks = 4:9, seed = 123) {
  mat_raw <- GetAssayData(obj, assay = "RNA", layer = "data")
  drop_nmf <- grepl("^MT-|^(HBA1|HBA2|HBB|HBD|HBE1|HBG1|HBG2|HBM|HBQ1|HBZ)$", rownames(mat_raw))
  mat_raw  <- mat_raw[!drop_nmf, , drop = FALSE]

  keep <- rowSums(mat_raw > 2) > (ncol(mat_raw) * 0.02)
  if (sum(keep) < 2000) {
    keep <- rowSums(mat_raw > 1.7) > (ncol(mat_raw) * 0.02)
  }
  mat <- as.matrix(mat_raw[keep, , drop = FALSE])

  mat <- mat - rowMeans(mat)
  mat[mat < 0] <- 0
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]

  prog_list <- list()
  for (r in ranks) {
    fit <- tryCatch(NMF::nmf(mat, rank = r, method = "snmf/r", seed = seed, nrun = 1),
                    error = function(e) NULL)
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

# ------------------------------------------------------------------------------
# 2. Consensus metaprogramme clustering (MP1-MP10; Fig. 2a; Supp. Fig. 3a-b)
# ------------------------------------------------------------------------------
jaccard_idx <- function(a, b) length(intersect(a, b)) / length(union(a, b))

robust_modules <- list()
for (samp in names(all_nmf)) {
  progs  <- all_nmf[[samp]]
  pnames <- names(progs)
  if (length(pnames) < 2) next

  m_n <- length(pnames)
  jmat <- matrix(0, nrow = m_n, ncol = m_n, dimnames = list(pnames, pnames))
  for (a in seq_len(m_n)) {
    for (b in a:m_n) {
      jv <- jaccard_idx(progs[[a]], progs[[b]])
      jmat[a, b] <- jv
      jmat[b, a] <- jv
    }
  }

  ranks_vec <- sub("_k[0-9]+$", "", pnames)
  keep_flag <- sapply(seq_len(m_n), function(i) {
    other_rank <- which(ranks_vec != ranks_vec[i])
    length(other_rank) > 0 && any(jmat[i, other_rank] >= jaccard_cut)
  })
  if (sum(keep_flag) == 0) next

  k_idx <- which(keep_flag)
  if (length(k_idx) == 1) {
    rep_names <- pnames[k_idx]
  } else {
    sub_j <- jmat[k_idx, k_idx, drop = FALSE]
    hc_in <- hclust(as.dist(1 - sub_j), method = "average")
    grp   <- cutree(hc_in, h = 1 - jaccard_cut)
    rep_names <- sapply(sort(unique(grp)), function(g) {
      mem <- which(grp == g)
      if (length(mem) == 1) return(rownames(sub_j)[mem])
      mean_j <- rowMeans(sub_j[mem, mem, drop = FALSE])
      rownames(sub_j)[mem[which.max(mean_j)]]
    })
  }

  for (nm in rep_names) {
    robust_modules[[paste0(samp, "_", nm)]] <- progs[[nm]]
  }
}
cat("Deduplicated robust intra-tumour modules:", length(robust_modules), "\n")

n_mod   <- length(robust_modules)
sim_mat <- matrix(0, nrow = n_mod, ncol = n_mod,
                  dimnames = list(names(robust_modules), names(robust_modules)))
for (i in seq_len(n_mod)) {
  for (j in i:n_mod) {
    v <- jaccard_idx(robust_modules[[i]], robust_modules[[j]])
    sim_mat[i, j] <- v
    sim_mat[j, i] <- v
  }
}

hc       <- hclust(as.dist(1 - sim_mat), method = "average")
mp_clust <- cutree(hc, k = n_mps)

raw_mps <- lapply(seq_len(n_mps), function(k) {
  genes <- unlist(robust_modules[mp_clust == k])
  names(sort(table(genes), decreasing = TRUE))[seq_len(min(top_n_genes, length(unique(genes))))]
})

anchor_markers <- list(
  MP1_Cycle_G2M           = c("HIST1H1B", "TOP2A", "CDK1", "MKI67", "TACC3", "RRM2", "KIFC1", "TPX2"),
  MP2_Surface_Trafficking = c("KIFC2", "BICDL2", "SNRNP70", "MROH1", "MYCL", "SH3GLB2", "RHPN1", "AGRN", "PWWP2B"),
  MP3_RNA_Splicing        = c("CCNL2", "LENG8", "ARGLU1", "CDK5RAP3", "PILRB", "LUC7L3", "PABPC1L", "TTLL3", "OGT"),
  MP4_Basal_pEMT          = c("KRT17", "S100A2", "AQP3", "KRT5", "ITGA3", "CD44", "ITGB4", "CLU", "COL4A5", "BCAM"),
  MP5_Stress_IEG          = c("FOS", "FOSB", "EGR1", "JUNB", "JUN", "DUSP1", "DUSP2", "SLC20A1", "ZFP36", "IER2"),
  MP6_IFN_Response        = c("IFI6", "TAP1", "B2M", "PSMB9", "ISG15", "IFI27", "IFI44L", "GBP1", "STAT1", "CXCL10"),
  MP7_Hypoxia             = c("NDRG1", "SLC6A8", "SLC2A1", "VEGFA", "EGLN3", "PFKFB3", "ENO2", "DDIT4", "PNCK", "ERO1A"),
  MP8_Metabolic           = c("ACTB", "OAZ1", "TMSB10", "CFL1", "GSTP1", "PPDPF", "S100A11", "UBA52", "NME2", "EEF2"),
  MP9_Uro_Differentiation = c("UPK2", "ADIRF", "PSCA", "UPK1A", "UPK3B", "TMEM97", "GRHL3", "SNCG", "IL1RN", "SPINK1"),
  MP10_Ep_Inflammation    = c("LCN2", "MUC1", "PLAAT4", "CEACAM6", "PIGR", "RARRES1", "SLPI", "PDZK1IP1", "CFB", "ASS1")
)

overlap_mat <- sapply(anchor_markers, function(anc) {
  sapply(raw_mps, function(g) length(intersect(g, anc)))
})
assigned_names <- character(n_mps)
used_targets   <- character(0)
for (step in seq_len(n_mps)) {
  rem_r <- which(!nzchar(assigned_names))
  rem_c <- setdiff(colnames(overlap_mat), used_targets)
  sub_o <- overlap_mat[rem_r, rem_c, drop = FALSE]
  best  <- which(sub_o == max(sub_o), arr.ind = TRUE)[1, ]
  r_idx <- rem_r[best[1]]
  c_nm  <- rem_c[best[2]]
  assigned_names[r_idx] <- c_nm
  used_targets <- c(used_targets, c_nm)
}

mp_signatures <- raw_mps[match(names(anchor_markers), assigned_names)]
names(mp_signatures) <- paste0("MP", seq_len(n_mps))
mp_label_map <- setNames(names(anchor_markers), names(mp_signatures))

stopifnot(!any(sapply(mp_signatures, function(g) "ERBB2" %in% g)))

# Enrichr pathway annotation for MP4 and MP9 (Supp. Fig. 3b)
tryCatch({
  enr_mp4 <- enrichr(mp_signatures[["MP4"]], c("GO_Biological_Process_2023", "MSigDB_Hallmark_2020"))
  enr_mp9 <- enrichr(mp_signatures[["MP9"]], c("GO_Biological_Process_2023", "MSigDB_Hallmark_2020"))
  enr_out <- bind_rows(
    lapply(names(enr_mp4), function(db) mutate(enr_mp4[[db]], MP = "MP4_Basal_pEMT", Database = db)),
    lapply(names(enr_mp9), function(db) mutate(enr_mp9[[db]], MP = "MP9_Uro_Differentiation", Database = db))
  )
  write.csv(enr_out, file.path(output_dir, "enrichr_MP4_MP9_pathways.csv"), row.names = FALSE)
}, error = function(e) {
  cat("Note: Enrichr query skipped (offline environment):", conditionMessage(e), "\n")
})

mp_long <- do.call(rbind, lapply(names(mp_signatures), function(mp_id) {
  data.frame(
    MP_id    = mp_id,
    MP_label = unname(mp_label_map[mp_id]),
    rank     = seq_along(mp_signatures[[mp_id]]),
    gene     = mp_signatures[[mp_id]],
    stringsAsFactors = FALSE
  )
}))
write.csv(mp_long, file.path(output_dir, "consensus_MP10_top30_genes.csv"), row.names = FALSE)
qs_save(mp_signatures, file.path(output_dir, "MP1_to_MP10_top30_signatures.qs"))

# ------------------------------------------------------------------------------
# 3. UCell scoring, plasticity (MP4 - MP9), and consensusMIBC projection (Fig. 2b,d)
# ------------------------------------------------------------------------------
mal <- AddModuleScore_UCell(mal, features = mp_signatures, name = "")
mal$plasticity <- mal$MP4 - mal$MP9

clin <- read.csv(clinical_fp, stringsAsFactors = FALSE)
clin_join <- clin %>% select(-any_of("outcome"))

mal_pre <- subset(mal, subset = timepoint == "Pre")
erbb2_log <- as.numeric(GetAssayData(mal_pre, assay = "RNA", layer = "data")["ERBB2", ])
mal_pre$erbb2_lognorm <- erbb2_log

mal_base <- mal_pre@meta.data %>%
  group_by(patient_id, outcome) %>%
  summarise(
    across(all_of(c(paste0("MP", 1:10), "plasticity", "erbb2_lognorm")), mean, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(clin_join, by = "patient_id")

ct_2d <- suppressWarnings(cor.test(mal_base$plasticity, mal_base$erbb2_lognorm, method = "spearman"))
cat(sprintf("Baseline ERBB2 vs plasticity (n = %d): Spearman rho = %.3f, P = %.4g\n",
            nrow(mal_base), unname(ct_2d$estimate), ct_2d$p.value))

pb_mal_lin  <- as.matrix(AverageExpression(mal_pre, assays = "RNA", layer = "data", group.by = "patient_id")$RNA)
pb_mal_log2 <- log2(pb_mal_lin + 1)

mibc_full <- getConsensusClass(pb_mal_log2, gene_id = "hgnc_symbol")
write.csv(mibc_full, file.path(output_dir, "baseline24_consensusMIBC_full831.csv"))

mp_all_genes <- unique(unlist(mp_signatures))
pb_no_mp <- pb_mal_log2[setdiff(rownames(pb_mal_log2), mp_all_genes), , drop = FALSE]
mibc_nonov <- getConsensusClass(pb_no_mp, gene_id = "hgnc_symbol")
write.csv(mibc_nonov, file.path(output_dir, "baseline24_consensusMIBC_nonoverlap794.csv"))

# ------------------------------------------------------------------------------
# 4. Clinical response comparisons (Fig. 2c; Supp. Fig. 3c-d,f)
# ------------------------------------------------------------------------------
x_cr <- mal_base$plasticity[mal_base$outcome == "CR"]
x_nr <- mal_base$plasticity[mal_base$outcome == "non-CR"]
p_exact_w <- as.numeric(coin::pvalue(
  coin::wilcox_test(mal_base$plasticity ~ factor(mal_base$outcome, levels = c("non-CR", "CR")),
                    distribution = "exact")
))
roc_obj <- pROC::roc(
  response  = factor(mal_base$outcome, levels = c("CR", "non-CR")),
  predictor = mal_base$plasticity,
  direction = "<",
  quiet     = TRUE
)
cat(sprintf("Baseline plasticity non-CR vs CR: AUROC = %.3f, exact Wilcoxon P = %.4g\n",
            as.numeric(pROC::auc(roc_obj)), p_exact_w))

if ("her2_ihc_ordinal" %in% colnames(mal_base)) {
  sub_ve <- mal_base %>% filter(!is.na(her2_ihc_ordinal))
  p_ve <- as.numeric(coin::pvalue(
    coin::wilcox_test(plasticity ~ factor(outcome, levels = c("non-CR", "CR")) | factor(her2_ihc_ordinal),
                      data = sub_ve, distribution = "exact")
  ))
  cat(sprintf("Exact stratified van Elteren P (controlling for HER2 IHC): %.4g\n", p_ve))

  sub_ve$y_noncr      <- as.integer(sub_ve$outcome == "non-CR")
  sub_ve$plasticity_z <- as.numeric(scale(sub_ve$plasticity))
  fit_firth <- logistf(y_noncr ~ plasticity_z + her2_ihc_ordinal, data = sub_ve)
  cat("Firth penalised logistic regression (adjusted for clinical HER2 IHC):\n")
  print(summary(fit_firth))
}

# ------------------------------------------------------------------------------
# 5. Within-tumour UMI-controlled ERBB2- vs ERBB2+ plasticity comparison
# ------------------------------------------------------------------------------
erbb2_cnt <- as.numeric(GetAssayData(mal_pre, assay = "RNA", layer = "counts")["ERBB2", ])
df_cell <- data.frame(
  patient_id = mal_pre$patient_id,
  erbb2_pos  = erbb2_cnt > 0,
  log10_umi  = log10(mal_pre$nCount_RNA),
  plasticity = mal_pre$plasticity,
  stringsAsFactors = FALSE
)

matched_res <- do.call(rbind, lapply(unique(df_cell$patient_id), function(pid) {
  sub <- df_cell[df_cell$patient_id == pid, , drop = FALSE]
  neg <- sub[!sub$erbb2_pos, , drop = FALSE]
  pos <- sub[sub$erbb2_pos, , drop = FALSE]
  if (nrow(neg) < 20 || nrow(pos) < 20) return(NULL)

  # Decile UMI reweighting
  brks <- unique(quantile(sub$log10_umi, probs = seq(0, 1, 0.1), na.rm = TRUE))
  if (length(brks) >= 3) {
    sub$umi_dec <- cut(sub$log10_umi, breaks = brks, include.lowest = TRUE)
    dec_tbl <- sub %>%
      group_by(umi_dec) %>%
      summarise(
        n_pos = sum(erbb2_pos), n_neg = sum(!erbb2_pos),
        m_pos = mean(plasticity[erbb2_pos]), m_neg = mean(plasticity[!erbb2_pos]),
        .groups = "drop"
      ) %>%
      filter(n_pos > 0, n_neg > 0)
    w_dec <- pmin(dec_tbl$n_pos, dec_tbl$n_neg)
    dec_diff <- sum(w_dec * (dec_tbl$m_neg - dec_tbl$m_pos)) / sum(w_dec)
  } else {
    dec_diff <- NA_real_
  }

  # 1:1 log10(UMI) caliper matching
  used     <- rep(FALSE, nrow(neg))
  pair_neg <- numeric(0)
  pair_pos <- numeric(0)
  for (i in seq_len(nrow(pos))) {
    diffs <- abs(neg$log10_umi - pos$log10_umi[i])
    diffs[used] <- Inf
    j <- which.min(diffs)
    if (is.finite(diffs[j]) && diffs[j] <= 0.05) {
      used[j]  <- TRUE
      pair_neg <- c(pair_neg, neg$plasticity[j])
      pair_pos <- c(pair_pos, pos$plasticity[i])
    }
  }
  if (length(pair_neg) == 0) return(NULL)

  data.frame(
    patient_id             = pid,
    n_pairs                = length(pair_neg),
    mean_erbb2_neg         = mean(pair_neg),
    mean_erbb2_pos         = mean(pair_pos),
    diff_caliper_neg_m_pos = mean(pair_neg) - mean(pair_pos),
    diff_decile_neg_m_pos  = dec_diff,
    stringsAsFactors       = FALSE
  )
}))

p_caliper <- wilcox.test(matched_res$mean_erbb2_neg, matched_res$mean_erbb2_pos, paired = TRUE)$p.value
p_decile  <- wilcox.test(matched_res$diff_decile_neg_m_pos, mu = 0)$p.value
cat(sprintf("Within-tumour UMI-matched ERBB2- vs ERBB2+ plasticity (n = %d tumours): caliper paired P = %.4g, decile P = %.4g\n",
            nrow(matched_res), p_caliper, p_decile))

write.csv(mal_base,    file.path(output_dir, "baseline24_patient_MP10_plasticity_ERBB2.csv"), row.names = FALSE)
write.csv(matched_res, file.path(output_dir, "within_tumor_UMI_matched_ERBB2_plasticity.csv"), row.names = FALSE)
qs_save(mal, file.path(output_dir, "malignant_with_MP10_plasticity.qs"))
