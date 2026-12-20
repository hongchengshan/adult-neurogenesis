#!/usr/bin/env Rscript

.args <- commandArgs(trailingOnly = TRUE)
.mode <- if (length(.args)) .args[[1L]] else "pearson"
.modes <- c("pearson", "cca", "cached", "markers", "cluster", "help")
if (!.mode %in% .modes) {
  stop("Choose one mode: ", paste(.modes, collapse = ", "), call. = FALSE)
}
if (identical(.mode, "help")) {
  cat(paste(.modes, collapse = " | "), "\n")
  quit(status = 0)
}

.ensure_dir <- function(path) {
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create ", path)
}

library(Seurat)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

library(ggplot2)

if (.mode %in% c("pearson", "cca")) {
  library(Seurat)
  human_NSC_sub <- readRDS(
    "/data/work/samap/human_NSC_GC.rds"
  )
  DefaultAssay(human_NSC_sub) <- "RNA"
  NSC_lineage <- readRDS(
    "/data/work/hecker/hecker_NSC_Ex.rds"
  )
  DefaultAssay(NSC_lineage) <- "RNA"
  human_NSC_sub$dataset <- "human"
  NSC_lineage$dataset  <- "chicken"
  common_genes <- intersect(rownames(NSC_lineage), rownames(human_NSC_sub))
  length(common_genes)
  NSC_lineage_sub <- subset(NSC_lineage, features = common_genes)
  HA_NSCs_sub  <- subset(human_NSC_sub,  features = common_genes)
  merge_NSC <- merge(
    x = HA_NSCs_sub,
    y = NSC_lineage_sub,
    add.cell.ids = c("human", "chicken"),
    project = "merge_NSC"
  )
  table(merge_NSC$dataset)
  table(merge_NSC$orig.ident, merge_NSC$dataset)

  table(merge_NSC$`dataset`)

  table(merge_NSC$`celltype_final`)

  merge_NSC$cross_species_neurogenesis <- paste(
    merge_NSC$dataset,
    merge_NSC$celltype_final,
    sep = "_"
  )
  table(merge_NSC$cross_species_neurogenesis)
  head(merge_NSC@meta.data[, c("dataset", "celltype_final", "cross_species_neurogenesis")])

  DefaultAssay(merge_NSC) <- "RNA"
}

if (.mode == "pearson") {
  .ensure_dir("/data/work/plot")
  library(Seurat)
  library(Matrix)
  library(pheatmap)
  library(RColorBrewer)
  merge_NSC <- NormalizeData(merge_NSC)
  avg_expr <- AverageExpression(
    merge_NSC,
    group.by = "cross_species_neurogenesis",
    assays = "RNA",
    slot = "data"
  )$RNA
  avg_expr_mat <- as.matrix(avg_expr)
  corr_mat <- cor(avg_expr_mat, method = "pearson")
  celltypes <- colnames(avg_expr_mat)
  annotation_col <- data.frame(
    Species = ifelse(grepl("^human", celltypes), "Human", "Chicken")
  )
  rownames(annotation_col) <- celltypes
  col_palette <- colorRampPalette(c("#003366","white","#990033"))(100)
  pheatmap(
    corr_mat,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    display_numbers = TRUE,
    number_format = "%.2f",
    color = col_palette,
    annotation_col = annotation_col,
    main = "Pearson correlation across cross_species_neurogenesis groups"
  )

  library(Seurat)
  library(Matrix)
  library(pheatmap)
  library(RColorBrewer)
  merge_NSC <- NormalizeData(merge_NSC)
  avg_expr <- AverageExpression(
    merge_NSC,
    group.by = "cross_species_neurogenesis",
    assays = "RNA",
    slot = "data"
  )$RNA
  avg_expr_mat <- as.matrix(avg_expr)
  corr_mat <- cor(avg_expr_mat, method = "pearson")
  celltypes <- colnames(avg_expr_mat)
  annotation_col <- data.frame(
    Species = ifelse(grepl("^human", celltypes), "Human", "Chicken")
  )
  rownames(annotation_col) <- celltypes
  breaks <- seq(0, 1, length.out = length(col_palette) + 1)
  pheatmap(
    corr_mat,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
      breaks = breaks,
    display_numbers = FALSE,
    number_format = "%.2f",
       cutree_rows = 3,
  cutree_cols = 3,
        width =6.7,
           height = 6,
    color = colorRampPalette(c("#2E8B57","white","#800080"))(100),
    annotation_col = annotation_col,
      filename = "/data/work/plot/Pearson_correlation_cross_human_chicken_allgenes_neurogenesis_allneuron.pdf",
       annotation_row = annotation_col,
    main = "Pearson correlation across cross_species_neurogenesis groups"
  )

  TF_table <- read.delim(
      "Homo_sapiens_TF.txt",
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE
  )
  TF_list <- unique(TF_table$Symbol)
  length(TF_list)
  shared_tf <- intersect(
      rownames(merge_NSC),
      TF_list
  )
  length(shared_tf)
  head(shared_tf)

  TF_table <- read.delim(
      "Homo_sapiens_TF.txt",
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE
  )
  TF_list <- unique(TF_table$Symbol)
  length(TF_list)
  shared_tf <- intersect(
      rownames(human_NSC_sub),
      TF_list
  )
  length(shared_tf)
  head(shared_tf)

  shared_tf <- intersect(
      rownames(merge_NSC),
      TF_list
  )

  library(Seurat)
  library(Matrix)
  library(pheatmap)
  library(RColorBrewer)
  TF_table <- read.delim(
      "Homo_sapiens_TF.txt",
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE
  )
  TF_list <- unique(TF_table$Symbol)
  length(TF_list)
  shared_tf <- intersect(
      rownames(merge_NSC),
      TF_list
  )
  length(shared_tf)
  head(shared_tf)
  merge_NSC_TF <- subset(
      merge_NSC,
      features = shared_tf
  )
  merge_NSC_TF <- NormalizeData(
      merge_NSC_TF,
      normalization.method = "LogNormalize",
      scale.factor = 10000
  )
  avg_expr <- AverageExpression(
      merge_NSC_TF,
      group.by = "cross_species_neurogenesis",
      assays = "RNA",
      slot = "data"
  )$RNA
  avg_expr <- as.matrix(avg_expr)
  corr_mat <- cor(
      avg_expr,
      method = "pearson"
  )
  celltypes <- colnames(avg_expr)
  annotation_col <- data.frame(
    Species = ifelse(grepl("^human", celltypes), "Human", "Chicken")
  )
  rownames(annotation_col) <- celltypes
  col_palette <- colorRampPalette(c("#2E8B57","white","#800080"))(100)
  breaks <- seq(0, 1, length.out = length(col_palette) + 1)
  pheatmap(
      corr_mat,
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
       annotation_col = annotation_col,
       annotation_row = annotation_col,
      cutree_rows = 3,
  cutree_cols = 3,
        width =6.7,
           height = 6,
      breaks =breaks,
      clustering_method = "complete",
      color = colorRampPalette(c("#2E8B57","white","#800080"))(100),
      display_numbers = FALSE,
       filename = "/data/work/plot/Pearson_correlation_cross_human_chicken_TF_neurogenesis_allneuron.pdf",
      main = "TF expression correlation"
  )

  class(avg_expr)
  str(avg_expr)
  dim(avg_expr)
}

if (.mode == "cca") {
  Idents(merge_NSC) <- merge_NSC$`dataset`

  obj_list <- SplitObject(merge_NSC, split.by = "dataset")

  for (nm in names(obj_list)) {
    DefaultAssay(obj_list[[nm]]) <- "RNA"
    obj_list[[nm]]$species <- nm
    obj_list[[nm]] <- RenameCells(obj_list[[nm]], add.cell.id = nm)
    if (anyDuplicated(rownames(obj_list[[nm]]))) {
      rownames(obj_list[[nm]]) <- make.unique(rownames(obj_list[[nm]]))
    }
  }
  common_genes <- Reduce(intersect, lapply(obj_list, rownames))
  length(common_genes)
  obj_list <- lapply(obj_list, function(x) {
    subset(x, features = common_genes)
  })
  obj_list <- lapply(obj_list, function(x) {
    x <- NormalizeData(x, verbose = FALSE)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
    x
  })
  features <- SelectIntegrationFeatures(
    object.list = obj_list,
    nfeatures = 3000
  )
  obj_list <- lapply(obj_list, function(x) {
    x <- ScaleData(x, features = features, verbose = FALSE)
    x
  })
  anchors <- FindIntegrationAnchors(
    object.list = obj_list,
    anchor.features = features,
    reduction = "cca",
    dims = 1:30
  )
  merge_NSC <- IntegrateData(
    anchorset = anchors,
    normalization.method = "LogNormalize"
  )

  merge_NSC <- ScaleData(merge_NSC)
  DefaultAssay(merge_NSC) <- "integrated"
  merge_NSC <- RunPCA(merge_NSC, npcs = 30, verbose = FALSE)
  merge_NSC <- RunUMAP(merge_NSC, dims = 1:30)
  merge_NSC <- FindNeighbors(merge_NSC, dims = 1:30)

}

if (.mode %in% c("cached", "markers", "cluster")) {
  library(Seurat)
  merge_NSC <- readRDS(
    "/data/work/samap/human_chicken_NSC_Ex.rds"
  )
  DefaultAssay(merge_NSC) <- "RNA"
}

if (.mode %in% c("cached", "cca") && !"cross_species_neurogenesis" %in% colnames(merge_NSC[[]])) {
  merge_NSC$cross_species_neurogenesis <- paste(
    merge_NSC$dataset,
    merge_NSC$celltype_final,
    sep = "_"
  )
  table(merge_NSC$cross_species_neurogenesis)
  head(merge_NSC@meta.data[, c("dataset", "celltype_final", "cross_species_neurogenesis")])
}

if (.mode %in% c("cached", "cca")) {
  .ensure_dir("/data/work/plot")
  cell_colors <- c(
  'human' = '#9A8CAE',
  'chicken' = '#F8BA9E'
  )
  p <- DimPlot(merge_NSC, label = FALSE, reduction = "umap",
          raster=FALSE,group.by ="dataset",cols = cell_colors)
  ggsave(plot = p, filename = "/data/work/plot/human_chicken_cross_species_dataset.png",bg = "transparent", dpi=600, width =7, height = 6)

  cell_colors <- c(
  'DACH2_CHD7_Ex' = '#807087',
  'SATB2_FOXP2_Ex' = '#E45A5F',
  'DACH2_SV2C_Ex' = '#e1a4c6',
  'DACH2_NDST4_Ex' = '#B2E5FB',
  'DACH2_LYPD1_Ex' = '#c7deef',
  'DACH2_GRIK1_Ex' = '#4A9D47',
  'DACH2_CCN2_Ex' = '#d2e0ac',
  'SATB2_BCL6_Ex' = '#74a893',
  'DACH2_MEIS2_Ex' = '#7587b1',
  'CACNA1H_SLIT1_Ex' = '#edeaa4',
  'SATB2_CCK_Ex' = '#e3d1db',
  'chicken_aNSC' = '#F19294',
  'chicken_DACH2_Ex' = '#C0937E',
  'chicken_DACH2+IMNs' = '#684797',
  'chicken_Hp_IMNs' = '#BDA7CB',
   'chicken_IMN_IPC' = "#5EC0AD",
  'chicken_NB' = '#e0bc58',
  'chicken_NRP2_Ex' = '#dc8e97',
  "chicken_NSC" = "#82D4FB",
  "chicken_SATB2_Ex" = "#FF33A1",
  "chicken_SATB2+IMNs" = "#FEE082",
  "human_mGC" = "#C7B889",
  "human_Immature" = "#8C33FF"
  )

  cell_colors <- c(
  'chicken_aNSC' = '#F19294',
  'chicken_DACH2_Ex' = '#C0937E',
  'chicken_DACH2+IMNs' = '#684797',
  'chicken_Hp_IMNs' = '#BDA7CB',
   'chicken_IMN_IPC' = "#5EC0AD",
  'chicken_NB' = '#e0bc58',
  'chicken_NRP2_Ex' = '#dc8e97',
  "chicken_NSC" = "#82D4FB",
  "chicken_SATB2_Ex" = "#FF33A1",
  "chicken_SATB2+IMNs" = "#FEE082",
  "human_mGC" = "#C7B889",
  "human_Immature" = "#F0C889",
  'human_NSC' = '#E7F4E2',
  'human_Neuroblast' = '#B5D9CD'
  )

  table(merge_NSC$cross_species_neurogenesis)
  p <- DimPlot(merge_NSC, label = FALSE, reduction = "umap",
          raster=FALSE,group.by ="cross_species_neurogenesis",cols = cell_colors)
  ggsave(plot = p, filename = "/data/work/plot/human_chicken_cross_species_neurogenesis.pdf", width =7.5, height = 6)

  p <- DimPlot(merge_NSC, label = FALSE, reduction = "umap",
          raster=FALSE,group.by ="cross_species_neurogenesis",cols = cell_colors)
  ggsave(plot = p, filename = "/data/work/plot/human_chicken_cross_species_neurogenesis.png",bg = "transparent", dpi=600, width =7.5, height = 6)

  print(DimPlot(merge_NSC, label = TRUE, reduction = "umap",
          raster=FALSE,group.by ="celltype_final", alpha = 0.3))
  colnames(merge_NSC@meta.data)
  if ("description_celltype" %in% colnames(merge_NSC[[]])) {
    print(DimPlot(merge_NSC, label = TRUE, reduction = "umap",
            raster=FALSE,group.by ="description_celltype", alpha = 0.3))
  }

  print(DimPlot(merge_NSC, label = TRUE, reduction = "umap",
          raster=FALSE,group.by ="dataset", alpha = 0.3))
}

if (.mode == "cca") {
  warning("Original call uses resexution = 0.5. Check whether this is ignored by your Seurat version before interpreting clusters.")
  merge_NSC <- FindClusters(merge_NSC, resexution = 0.5)

  table(merge_NSC$`species`)
  print(DimPlot(merge_NSC, label = TRUE, reduction = "umap",
          raster=FALSE,group.by ="celltype_final", alpha = 0.3))
  DefaultAssay(merge_NSC) <- "RNA"
  if (!file.exists("/data/work/samap/human_chicken_NSC_Ex.rds")) {
    saveRDS(merge_NSC, file = '/data/work/samap/human_chicken_NSC_Ex.rds')
  } else {
    message("Existing cache retained. The new CCA object remains in memory for this run.")
  }
}

if (.mode == "markers") {
  .ensure_dir("/data/work/hdWGCNA")
  DefaultAssay(merge_NSC) <- "RNA"

  human_IMNs <- subset(
    merge_NSC,
    subset = dataset %in% "human"
  )

  library("tidyverse")

  Idents(human_IMNs) <- human_IMNs$`celltype_final`
  human_IMNs.markers <- FindAllMarkers(human_IMNs, only.pos = TRUE)
  markers <- human_IMNs.markers %>%
      group_by(cluster) %>%
      dplyr::filter(avg_log2FC >0.5) %>%
      dplyr::filter(p_val_adj <0.05)
  write.csv(markers, file = "/data/work/hdWGCNA/human_IMNs_DEG.csv")

  print(FeaturePlot(merge_NSC, features = c("NEUROD6")))
  print(FeaturePlot(merge_NSC, features = c("SCN3B")))
  print(FeaturePlot(merge_NSC, features = c("STMN2")))
  print(FeaturePlot(merge_NSC, features = c("MBP")))
  print(FeaturePlot(merge_NSC, features = c("PLP1", "VCAN", "DCX")))
}

if (.mode == "cluster") {
  if (!"integrated_snn_res.0.8" %in% colnames(merge_NSC[[]])) {
    stop("The original cluster analysis requires integrated_snn_res.0.8 in the existing cache.")
  }
  print(DimPlot(merge_NSC, label = TRUE, reduction = "umap",
          raster=FALSE,group.by ="integrated_snn_res.0.8", alpha = 0.3))
  library(Seurat)
  library(pheatmap)
  Idents(merge_NSC) <- "integrated_snn_res.0.8"
  DefaultAssay(merge_NSC) <- "RNA"
  avg_list <- AverageExpression(
    object = merge_NSC,
    assays = "RNA",
    group.by = "integrated_snn_res.0.8",
    slot = "data"
  )
  avg_exp <- avg_list[["RNA"]]
  avg_exp <- as.matrix(avg_exp)
  dim(avg_exp)
  head(avg_exp[, 1:min(5, ncol(avg_exp))])
  cor_mat <- cor(
    avg_exp,
    method = "spearman",
    use = "pairwise.complete.obs"
  )
  pheatmap(
    cor_mat,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    display_numbers = TRUE,
    number_format = "%.2f",
    fontsize_number = 8,
    main = "Cluster correlation based on average expression"
  )
}
