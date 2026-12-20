#!/usr/bin/env Rscript
# =============================================================================
# 补充验证脚本_服务器补跑.R
# 针对严苛 PNAS 复审中可由现有服务器数据 2 分钟补完的 3 项小验证（A4）：
#   1) 修复 Seurat RunPCA(seed.use = 42) 覆盖全局随机种子的 bug，
#      做 10 次真正独立的随机剔除 50 基因对照（输出均值 ± SD 与区间）
#   2) 核查 Subadult/DVR (yaDVR) 成熟兴奋性神经元中 medialP/ArcoP (33.8%)
#      与 Unknown (25.7%) 的原因（高置信度 score >= 0.5 过滤 + 弓状皮质标记）
#   3) 可选：NSC/aNSC 转移阈值敏感性分析（0.6 / 0.7 / 0.8 / 0.9）
#
# 在已有 ref、q_imn、q_mat、pred_imn_full、pred_mat_full、base_feats 的
# Notebook 会话中直接拷贝运行即可。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

out_a4 <- "/data/work/Fig5_A4_extra_checks_20261219"
dir.create(out_a4, recursive = TRUE, showWarnings = FALSE)

# 1) 10 次真正独立的随机剔除 50 基因对照（先一次性抽好 10 组基因，杜绝 RunPCA 重置种子）
set.seed(20261219)
rand_sets <- lapply(1:10, function(i) sample(base_feats, 50))
# 验证 10 组确实彼此不同
cat("第 1 组与第 2 组随机基因重叠数（正常应约 2–4 个）：",
    length(intersect(rand_sets[[1]], rand_sets[[2]])), "\n")

run_transfer_safe <- function(ref_obj, query_obj, feats, label_col, dims = 1:30) {
  ref_tmp <- ScaleData(ref_obj, features = feats, verbose = FALSE)
  ref_tmp <- RunPCA(ref_tmp, features = feats, npcs = max(dims), verbose = FALSE)
  anc <- FindTransferAnchors(
    reference = ref_tmp, query = query_obj,
    features = feats, dims = dims,
    reference.reduction = "pca", normalization.method = "LogNormalize",
    verbose = FALSE
  )
  TransferData(anchorset = anc, refdata = ref_tmp@meta.data[[label_col]], dims = dims, verbose = FALSE)
}

rand_res <- do.call(rbind, lapply(seq_along(rand_sets), function(i) {
  rf <- setdiff(base_feats, rand_sets[[i]])
  pr <- run_transfer_safe(ref, q_imn, rf, ref_label_col)
  data.frame(
    replicate = i,
    agreement_pct = round(100 * mean(pr$predicted.id == pred_imn_full$predicted.id), 2),
    mean_max_score = round(mean(pr$prediction.score.max), 3)
  )
}))
cat("\n=== 1) 10 次真正独立随机剔除 50 基因对照 ===\n")
print(rand_res)
cat(sprintf("汇总：mean = %.2f%%, SD = %.2f%%, range = %.2f%%–%.2f%%\n",
            mean(rand_res$agreement_pct), sd(rand_res$agreement_pct),
            min(rand_res$agreement_pct), max(rand_res$agreement_pct)))
write.csv(rand_res, file.path(out_a4, "01_random50_10replicates.csv"), row.names = FALSE)

# 2) 核查 yaDVR 成熟神经元 vs IMN（全量 vs 高置信度 score >= 0.5）
df_imn_chk <- cbind(q_imn@meta.data[, c("sample", "stage")],
                    pred_label = pred_imn_full$predicted.id,
                    pred_score = pred_imn_full$prediction.score.max)
df_mat_chk <- cbind(q_mat@meta.data[, c("sample", "stage")],
                    pred_label = pred_mat_full$predicted.id,
                    pred_score = pred_mat_full$prediction.score.max)

cat("\n=== 2A) 高置信度 (prediction.score.max >= 0.5) 下的 yaDVR 分布 ===\n")
cat("yaDVR IMNs (score>=0.5, 保留率", round(100 * mean(df_imn_chk$pred_score[df_imn_chk$sample == "yaDVR"] >= 0.5), 1), "%):\n")
print(round(100 * prop.table(table(df_imn_chk$pred_label[df_imn_chk$sample == "yaDVR" & df_imn_chk$pred_score >= 0.5])), 1))
cat("yaDVR Mature Ex (score>=0.5, 保留率", round(100 * mean(df_mat_chk$pred_score[df_mat_chk$sample == "yaDVR"] >= 0.5), 1), "%):\n")
print(round(100 * prop.table(table(df_mat_chk$pred_label[df_mat_chk$sample == "yaDVR" & df_mat_chk$pred_score >= 0.5])), 1))

cat("\n=== 2B) yaDVR 成熟神经元各迁移标签下的弓状皮质/内脑区标志基因平均表达 ===\n")
yad_idx <- which(q_mat$sample == "yaDVR")
q_yad <- q_mat[, yad_idx]
q_yad$pred_label <- pred_mat_full$predicted.id[yad_idx]
mk_chk <- intersect(c("LHX9", "NRP2", "DACH2", "SATB2", "RORB", "PCP4", "TLE4"), rownames(q_yad))
if (length(mk_chk) > 0) {
  dat_y <- SeuratObject::GetAssayData(q_yad, assay = "RNA", slot = "data")[mk_chk, , drop = FALSE]
  tb_y <- sapply(split(seq_len(ncol(dat_y)), q_yad$pred_label), function(ix) round(rowMeans(dat_y[, ix, drop = FALSE]), 3))
  print(tb_y)
  write.csv(tb_y, file.path(out_a4, "02_yaDVR_mature_markers.csv"))
}

# 3) 可选：NSC / aNSC 转移分数阈值敏感性分析（如有 combined_ast 预测对象）
# 只需把下面路径改成你 anno_ast.R 的预测输出 RDS（含 predicted.id 和 prediction.score.max）
ast_pred_rds <- "/data/work/three_species_ast_obj_predicted.rds"
if (file.exists(ast_pred_rds)) {
  ast <- readRDS(ast_pred_rds)
  am <- ast@meta.data
  sens <- do.call(rbind, lapply(c(0.6, 0.7, 0.8, 0.9), function(th) {
    data.frame(
      threshold = th,
      n_NSC  = sum(am$predicted.id == "NSC_radial_glia_like" & am$prediction.score.max > th, na.rm = TRUE),
      n_aNSC = sum(am$predicted.id == "Developmental_progenitor_like" & am$prediction.score.max > th, na.rm = TRUE)
    )
  }))
  cat("\n=== 3) NSC / aNSC 转移阈值敏感性 ===\n")
  print(sens)
  write.csv(sens, file.path(out_a4, "03_NSC_threshold_sensitivity.csv"), row.names = FALSE)
} else {
  message("\n提示：若需跑 NSC/aNSC 阈值敏感性，请把 ast_pred_rds 改为你的星形胶质预测对象路径。")
}
