#!/usr/bin/env Rscript
# SI Note 6: Mature excitatory neuron baseline control & marker-ablation validation for Fig. 5.
# Recomputes reference PCA cleanly on each feature subset to prevent excluded-gene leakage
# and pre-samples random 50-gene sets before the loop so Seurat RunPCA(seed.use=42) does not
# reset the random draws.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 03_Fig5_mature_baseline_and_ablation.R <magpie_reanno.rds> <embryonic_chicken_ref.rds> <out_dir> [ref_label_col=celltype_annot]")
}
magpie_rds    <- args[1]
ref_rds       <- args[2]
out_dir       <- args[3]
ref_label_col <- if (length(args) >= 4) args[4] else "celltype_annot"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pica_serica <- readRDS(magpie_rds)
ref         <- readRDS(ref_rds)
DefaultAssay(pica_serica) <- "RNA"
DefaultAssay(ref)         <- "RNA"

if (length(VariableFeatures(ref)) == 0) {
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = 3000, verbose = FALSE)
}
base_feats <- intersect(VariableFeatures(ref), rownames(pica_serica))
q_imn <- subset(pica_serica, subset = celltype_new == "IMNs")
q_mat <- subset(pica_serica, subset = celltype_new == "Excitatory")

run_transfer <- function(ref_obj, query_obj, feats, label_col, dims = 1:30) {
  ref_tmp <- ScaleData(ref_obj, features = feats, verbose = FALSE)
  ref_tmp <- RunPCA(ref_tmp, features = feats, npcs = max(dims), verbose = FALSE)
  anc <- FindTransferAnchors(
    reference = ref_tmp, query = query_obj, features = feats, dims = dims,
    reference.reduction = "pca", normalization.method = "LogNormalize", verbose = FALSE
  )
  TransferData(anchorset = anc, refdata = ref_tmp@meta.data[[label_col]], dims = dims, verbose = FALSE)
}

pred_imn_full <- run_transfer(ref, q_imn, base_feats, ref_label_col)
pred_mat_full <- run_transfer(ref, q_mat, base_feats, ref_label_col)
write.csv(cbind(q_imn@meta.data[, c("sample", "stage", "celltype_new")], pred_imn_full[, c("predicted.id", "prediction.score.max")]),
          file.path(out_dir, "IMN_full_transfer.csv"))
write.csv(cbind(q_mat@meta.data[, c("sample", "stage", "celltype_new")], pred_mat_full[, c("predicted.id", "prediction.score.max")]),
          file.path(out_dir, "MatureEx_full_transfer.csv"))

# Ablation 1: exclude DACH2, SATB2, NRP2
pred_no3 <- run_transfer(ref, q_imn, setdiff(base_feats, c("DACH2", "SATB2", "NRP2")), ref_label_col)

# Ablation 2: exclude top 50 regional markers in the embryonic reference
Idents(ref) <- ref@meta.data[[ref_label_col]]
reg_labels <- intersect(c("NidoP", "MesoP", "medialP/ArcoP", "HyperP", "HA/NidoP", "HD/MesoP"), levels(Idents(ref)))
mk <- FindAllMarkers(subset(ref, idents = reg_labels), features = base_feats, only.pos = TRUE, max.cells.per.ident = 1000, verbose = FALSE)
top50 <- mk %>% arrange(p_val_adj, desc(avg_log2FC)) %>% pull(gene) %>% unique() %>% head(50)
pred_no50 <- run_transfer(ref, q_imn, setdiff(base_feats, top50), ref_label_col)

# Ablation 3: 10 independent random 50-gene exclusions (pre-drawn before RunPCA)
set.seed(20261219)
rand_sets <- lapply(1:10, function(i) sample(base_feats, 50))
rand_res <- do.call(rbind, lapply(seq_along(rand_sets), function(i) {
  pr <- run_transfer(ref, q_imn, setdiff(base_feats, rand_sets[[i]]), ref_label_col)
  data.frame(replicate = i,
             agreement_pct = round(100 * mean(pr$predicted.id == pred_imn_full$predicted.id), 2),
             mean_max_score = round(mean(pr$prediction.score.max), 3))
}))
write.csv(rand_res, file.path(out_dir, "01_random50_10replicates.csv"), row.names = FALSE)

# Independent validation of held-out markers after 3-gene exclusion
g3 <- intersect(c("DACH2", "SATB2", "NRP2"), rownames(q_imn))
dat_imn <- SeuratObject::GetAssayData(q_imn, assay = "RNA", slot = "data")[g3, , drop = FALSE]
indep_val <- sapply(split(seq_len(ncol(dat_imn)), pred_no3$predicted.id),
                    function(ix) round(rowMeans(dat_imn[, ix, drop = FALSE]), 3))
write.csv(indep_val, file.path(out_dir, "Ablation_no3_independent_marker_validation.csv"))

summary_tbl <- data.frame(
  ablation = c("no_DACH2_SATB2_NRP2", "no_top50_regional", "random50_mean_10reps"),
  agreement_pct = c(
    round(100 * mean(pred_no3$predicted.id == pred_imn_full$predicted.id), 2),
    round(100 * mean(pred_no50$predicted.id == pred_imn_full$predicted.id), 2),
    round(mean(rand_res$agreement_pct), 2)
  ),
  mean_max_score = c(
    round(mean(pred_no3$prediction.score.max), 3),
    round(mean(pred_no50$prediction.score.max), 3),
    round(mean(rand_res$mean_max_score), 3)
  )
)
write.csv(summary_tbl, file.path(out_dir, "ablation_summary.csv"), row.names = FALSE)
print(summary_tbl)
