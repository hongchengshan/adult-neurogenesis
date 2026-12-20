#!/usr/bin/env Rscript

.args <- commandArgs(trailingOnly = TRUE)
.mode <- if (length(.args)) .args[[1L]] else "chicken"
.modes <- c("chicken", "human", "ol", "ol-original", "help")
if (!.mode %in% .modes) {
  stop("Choose one mode: ", paste(.modes, collapse = ", "), call. = FALSE)
}
if (identical(.mode, "help")) {
  cat(paste(.modes, collapse = " | "), "\n")
  quit(status = 0)
}

.script_dir <- local({
  paths <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  args <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(paths)) dirname(normalizePath(tail(paths, 1)[[1]])) else if (length(args)) {
    dirname(normalizePath(sub("^--file=", "", args[[1]])))
  } else getwd()
})

.input <- function(path) {
  if (!file.exists(path)) {
    local_file <- file.path(.script_dir, basename(path))
    if (!file.exists(local_file)) stop("Missing input: ", path, " or ", local_file, call. = FALSE)
    path <- local_file
  }
  message("Input: ", path)
  path
}

.output <- function(path) {
  folder <- dirname(path)
  if (!dir.exists(dirname(folder)) || file.access(dirname(folder), 2) != 0L) {
    if (!dir.exists(folder) || file.access(folder, 2) != 0L) folder <- file.path(.script_dir, "plot")
  }
  if (dir.exists(folder) && file.access(folder, 2) != 0L) folder <- file.path(.script_dir, "plot")
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
  path <- file.path(folder, basename(path))
  message("Output: ", path)
  path
}

if (.mode == "chicken") {
  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_chicken_NSC_AUC_zscore_flitered3.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  selected_TFs <- c(
  "SOX9",
  "BCL6",
  "WT1",
  "MNT",
  "NFYC",
  "GLI3",
  "JUN",
  "HINFP",
  "NR2F6",
  "PRDM1",
  "NEUROD2",
  "NFKB2",
  "STAT3",
  "NHLH2",
  "FLI1",
  "SMAD3",
  "IRF8",
  "NR2F1",
  "SOX2",
  "MEIS1",
  "TCF12",
  "RFX4",
  "MEIS2",
  "ZBTB18"
  )
  mat2 <- mat[selected_TFs, ]
  mat2 <- mat2[, c(
      "NSC","aNSC",
      "neuroblast",
      "EXC_GLU-8"
  )]
  pheatmap(
      mat2,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
     color = colorRampPalette( c("#aaa1ce", "white", "#ffa631"))(100),
       width = 5,
           height = 8,
       filename = .output("/data/work/plot/heatmap_eRegulon_neurogenic_top5_yellow.pdf"),
      fontsize_row = 10,
      fontsize_col = 12
  )

  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_chicken_NSC_AUC_zscore_flitered3.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  selected_TFs <- c(
  "SOX9",
  "BCL6",
  "WT1",
  "MNT",
  "NFYC",
  "GLI3",
  "JUN",
  "HINFP",
  "NR2F6",
  "PRDM1",
  "NEUROD2",
  "NFKB2",
  "STAT3",
  "NHLH2",
  "FLI1",
  "SMAD3",
  "IRF8",
  "NR2F1",
  "SOX2",
  "MEIS1",
  "TCF12",
  "RFX4",
  "MEIS2",
  "ZBTB18"
  )
  mat2 <- mat[selected_TFs, ]
  mat2 <- mat2[, c(
      "NSC","aNSC",
      "neuroblast",
      "EXC_GLU-8"
  )]
  pheatmap(
      mat2,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
       width = 5,
          border_color = NA,
           height = 8,
       filename = .output("/data/work/plot/heatmap_eRegulon_neurogenic_top5_final2.pdf"),
      fontsize_row = 10,
      fontsize_col = 12
  )

  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_chicken_OL_AUC_zscore.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  top_tfs <- c()
  for(cell in colnames(mat)){
    top_tfs <- c(top_tfs, names(sort(mat[, cell], decreasing = TRUE)[1:5]))
  }
  top_tfs <- unique(top_tfs)
  mat_sub <- mat[top_tfs, ]
  pheatmap(
      mat_sub,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
        width = 5,
           height = 8,
      filename = .output("/data/work/plot/heatmap_eRegulon_OL_top5_final.pdf"),
      border_color = NA,
      fontsize_row = 10,
      fontsize_col = 12
  )
}

if (.mode == "human") {
  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_human_NSC_AUC_zscore_flitered.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  selected_TFs <- c(
    "BCL6",
    "MXI1",
  "HINFP",
    "PRDM1",
    "ZBTB20",
    "STAT3",
    "FLI1",
    "SMAD3",
    "IRF8",
    "MEIS1","NR2F1","TCF12","RFX4"
  )
  mat2 <- mat[selected_TFs, ]
  mat2 <- mat2[, c(
      "NSC",
      "Neuroblast",
      "Immature"
  )]
  pheatmap(
      mat2,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      color = colorRampPalette(
          c("#2166AC","white","#B2182B")
      )(100),
      border_color = NA,
      fontsize_row = 10,
      fontsize_col = 12
  )

  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_human_NSC_AUC_zscore_flitered.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  top_tfs <- c()
  for(cell in colnames(mat)){
    top_tfs <- c(top_tfs, names(sort(mat[, cell], decreasing = TRUE)[1:5]))
  }
  top_tfs <- unique(top_tfs)
  mat_sub <- mat[top_tfs, ]
  mat_sub <- mat_sub[, c(
      "NSC",
      "Neuroblast",
      "Immature"
  )]
  pheatmap(
      mat_sub,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      color = colorRampPalette(
          c("#2166AC","white","#B2182B")
      )(100),
      border_color = NA,
      fontsize_row = 10,
      fontsize_col = 12
  )

  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_human_OL_AUC_zscore_flitered.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  selected_TFs <- c(
  "HNF1A", "NR2C2", "PPARA", "IRF2", "SOX8", "FOXO1", "MITF", "ETV5", "SPI1", "IRF1", "PPARD", "PRDM1"
  )
  mat2 <- mat[selected_TFs, ]
  mat2 <- mat2[, c(
      "OPC",
      "IOL",
      "OL"
  )]
  pheatmap(
      mat2,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      color = colorRampPalette(
          c("#2166AC","white","#B2182B")
      )(100),
      border_color = NA,
      fontsize_row = 10,
      fontsize_col = 12
  )

  library(pheatmap)
  df <- read.delim(
      .input("/data/work/scenic/mean_by_celltype_human_OL_AUC_zscore_flitered.tsv"),
      check.names = FALSE
  )
  rownames(df) <- df$celltype_final
  df$celltype_final <- NULL
  df[] <- lapply(df, as.numeric)
  mat <- t(as.matrix(df))
  top_tfs <- c()
  for(cell in colnames(mat)){
    top_tfs <- c(top_tfs, names(sort(mat[, cell], decreasing = TRUE)[1:5]))
  }
  top_tfs <- unique(top_tfs)
  mat_sub <- mat[top_tfs, ]
  mat_sub <- mat_sub[, c(
      "OPC",
      "IOL",
      "OL"
  )]
  pheatmap(
      mat_sub,
      scale = "row",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      color = colorRampPalette(
          c("#2166AC","white","#B2182B")
      )(100),
      border_color = NA,
      fontsize_row = 10,
      fontsize_col = 12
  )
}

if (.mode == "ol-original") {
  warning("Initial OL calculation includes V1 when present and may yield NA. Use mode ol for the subsequent filtered analysis.")
  library(dplyr)
  library(data.table)
  library(pheatmap)
  human_auc <- fread(
      .input("/data/work/scenic/human_OL_AUC_score_df_with_meta.tsv"),
      data.table = FALSE
  )
  chicken_auc <- fread(
      .input("/data/work/scenic/chicken_OL_AUC_score_df_with_meta.tsv"),
      data.table = FALSE
  )
  common_tf <- intersect(
      colnames(human_auc),
      colnames(chicken_auc)
  )
  common_tf <- setdiff(
      common_tf,
      c(
          "Unnamed: 0",
          "celltype_final"
      )
  )
  cat(length(common_tf), "shared regulons\n")
  human_auc2 <- human_auc[
      ,
      c(common_tf, "celltype_final")
  ]
  chicken_auc2 <- chicken_auc[
      ,
      c(common_tf, "celltype_final")
  ]
  human_mean <-
      human_auc2 %>%
      group_by(celltype_final) %>%
      summarise(
          across(
              everything(),
              mean
          )
      )
  chicken_mean <-
      chicken_auc2 %>%
      group_by(celltype_final) %>%
      summarise(
          across(
              everything(),
              mean
          )
      )
  human_mat <- as.data.frame(human_mean)
  rownames(human_mat) <- human_mat$celltype_final
  human_mat$celltype_final <- NULL
  human_mat <- as.matrix(human_mat)
  chicken_mat <- as.data.frame(chicken_mean)
  rownames(chicken_mat) <- chicken_mat$celltype_final
  chicken_mat$celltype_final <- NULL
  chicken_mat <- as.matrix(chicken_mat)
  corr_mat <- matrix(
      NA,
      nrow = nrow(human_mat),
      ncol = nrow(chicken_mat)
  )
  rownames(corr_mat) <- rownames(human_mat)
  colnames(corr_mat) <- rownames(chicken_mat)
  for(i in 1:nrow(human_mat)){
      for(j in 1:nrow(chicken_mat)){
          corr_mat[i,j] <- cor(
              human_mat[i, ],
              chicken_mat[j, ],
              method = "spearman"
          )
      }
  }
  round(corr_mat,3)
  mycolor <- colorRampPalette(
      c(
          "#2166AC",
          "white",
          "#B2182B"
      )
  )(100)
  pheatmap(
      corr_mat,
      color = mycolor,
      breaks = seq(
          0,
          1,
          length.out = 101
      ),
      display_numbers = TRUE,
      number_format = "%.2f",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      fontsize = 12,
      border_color = "grey80",
      main = "Cross-species regulon conservation"
  )

  length(common_tf)
  dim(human_mat)
  dim(chicken_mat)
  str(human_mat)
  str(chicken_mat)
  apply(human_mat,1,sd)
  apply(chicken_mat,1,sd)
}

if (.mode == "ol") {
  library(dplyr)
  library(data.table)
  library(pheatmap)
  human_auc <- fread(
      .input("/data/work/scenic/human_OL_AUC_score_df_with_meta.tsv"),
      data.table = FALSE
  )
  chicken_auc <- fread(
      .input("/data/work/scenic/chicken_OL_AUC_score_df_with_meta.tsv"),
      data.table = FALSE
  )
  common_tf <- intersect(colnames(human_auc), colnames(chicken_auc))
  common_tf <- setdiff(common_tf, c("V1", "Unnamed: 0", "celltype_final"))
  common_tf <- common_tf[!grepl("^V[0-9]+$", common_tf)]
  cat("共有", length(common_tf), "个共同TF\n")
  human_auc2 <- human_auc[, c(common_tf, "celltype_final")]
  chicken_auc2 <- chicken_auc[, c(common_tf, "celltype_final")]
  human_mean <- human_auc2 %>%
    group_by(celltype_final) %>%
    summarise(across(all_of(common_tf), mean, na.rm = TRUE))
  chicken_mean <- chicken_auc2 %>%
    group_by(celltype_final) %>%
    summarise(across(all_of(common_tf), mean, na.rm = TRUE))
  corr_mat <- matrix(NA,
                     nrow = nrow(human_mean),
                     ncol = nrow(chicken_mean))
  rownames(corr_mat) <- human_mean$celltype_final
  colnames(corr_mat) <- chicken_mean$celltype_final
  for(i in 1:nrow(human_mean)){
    for(j in 1:nrow(chicken_mean)){
      corr_mat[i,j] <- cor(as.numeric(human_mean[i, -1]),
                           as.numeric(chicken_mean[j, -1]),
                           method = "spearman",
                           use = "pairwise.complete.obs")
    }
  }

  diag_score <- diag(corr_mat)
  mean_score <- mean(diag_score, na.rm = TRUE)
  print(mean_score)
}
