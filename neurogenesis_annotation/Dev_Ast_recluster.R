#!/usr/bin/env Rscript

dir.create("/data/work", recursive = TRUE, showWarnings = FALSE)

library("Seurat")
library("tidyverse")
library("cowplot")
library("patchwork")

library('ggplot2')

dev_ast <- readRDS('/data/work/dev_ast.rds')

dev_ast

Idents(dev_ast) <- dev_ast$`stage`

stage_to_keep <- c("E11","E13","E15","E17","E19")

dev_ast <- subset(dev_ast, subset = stage %in% stage_to_keep)

table(dev_ast$stage)

Idents(dev_ast) <- dev_ast$`stage`

dev_ast_list <- SplitObject(dev_ast, split.by = "stage")

for (name in names(dev_ast_list)) {

    dev_ast_list[[name]] <- NormalizeData(dev_ast_list[[name]], normalization.method = "LogNormalize", assay = "RNA")

    dev_ast_list[[name]] <- FindVariableFeatures(dev_ast_list[[name]], assay = "RNA", nfeatures = 3000, selection.method = "vst")
}

dev_ast_list

integrated_features <- SelectIntegrationFeatures(object.list = dev_ast_list)

dev_ast_list <- lapply(X = dev_ast_list, FUN = function(x) {
    x <- ScaleData(x, features = integrated_features, verbose = FALSE)
    x <- RunPCA(x, features = integrated_features, verbose = FALSE)
})

anchors <- FindIntegrationAnchors(object.list = dev_ast_list, anchor.features = integrated_features, reduction = "rpca")

dev_ast <- IntegrateData(anchorset = anchors, normalization.method = "LogNormalize")

variable_feature <- rownames(dev_ast)

dev_ast <- ScaleData(dev_ast, features = variable_feature, vars.to.regress = c("nCount_RNA"))

options(repr.plot.width = 9, repr.plot.height = 9)
DefaultAssay(dev_ast) <- "integrated"

dev_ast <- RunPCA(dev_ast, assay = "integrated", verbose = T)

dev_ast <- FindNeighbors(dev_ast, dims = 1:40, reduction = "pca")

library(dplyr)

dev_ast <- RunUMAP(dev_ast, dims = 1:40, verbose = TRUE)

cluster_results <- list()

for (i in c(0.3,0.6,0.9,1,1.2,1.5, 1.8, 2)) {
  dev_ast <- FindClusters(dev_ast, resolution = i)

  res_col_name <- paste0("integrated_snn_res.", i)
  new_col_name <- paste0("ast_", res_col_name)
  colnames(dev_ast@meta.data)[colnames(dev_ast@meta.data) == res_col_name] <- new_col_name

  cluster_results[[paste0("resolution_", i)]] <- dev_ast

  plot <- DimPlot(dev_ast, reduction = "umap", label = TRUE) +
    labs(title = paste0("Resolution: ", i))
  print(plot)
}

saveRDS(dev_ast, file = '/data/work/dev_ast_unannotated.rds')
