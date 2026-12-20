#!/usr/bin/env Rscript

.magpie_script <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  if (length(files)) return(normalizePath(tail(files, 1L)[[1L]]))
  cmd <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(cmd)) stop("Run with Rscript or source this file by path.")
  normalizePath(sub("^--file=", "", cmd[[1L]]))
})
source(file.path(dirname(.magpie_script), "..", "magpie_annotation", "magpie_io.R"), local = TRUE)


library("Seurat")
library("tidyverse")
library("cowplot")
library("patchwork")

library('ggplot2')

pica_serica_brain_obj <- .magpie_metadata(readRDS(.magpie_input('/data/work/pica_serica/data/pica_serica_9samples_singlet_merged.rds')))

pica_serica_brain_obj$log10GenesPerUMI <- log10(pica_serica_brain_obj$nFeature_RNA) / log10(pica_serica_brain_obj$nCount_RNA)

pica_serica_brain_obj <- subset(pica_serica_brain_obj, subset = nFeature_RNA > 100 & nFeature_RNA < 5000 &
                                 nCount_RNA > 300 & nCount_RNA < 10000 & log10GenesPerUMI > 0.8)

pica_serica_brain_obj

pica_serica_brain_obj

Idents(pica_serica_brain_obj) <- pica_serica_brain_obj$`sample`

pica_serica_brain_obj_list <- SplitObject(pica_serica_brain_obj, split.by = "sample")

for (name in names(pica_serica_brain_obj_list)) {

    pica_serica_brain_obj_list[[name]] <- NormalizeData(pica_serica_brain_obj_list[[name]], normalization.method = "LogNormalize", assay = "RNA")

    pica_serica_brain_obj_list[[name]] <- FindVariableFeatures(pica_serica_brain_obj_list[[name]], assay = "RNA", nfeatures = 3000, selection.method = "vst")
}

integrated_features <- SelectIntegrationFeatures(object.list = pica_serica_brain_obj_list)

pica_serica_brain_obj_list <- lapply(X = pica_serica_brain_obj_list, FUN = function(x) {
    x <- ScaleData(x, features = integrated_features, verbose = FALSE)
    x <- RunPCA(x, features = integrated_features, verbose = FALSE)
})

anchors <- FindIntegrationAnchors(object.list = pica_serica_brain_obj_list, anchor.features = integrated_features, reduction = "rpca")

pica_serica_brain_obj <- IntegrateData(anchorset = anchors, normalization.method = "LogNormalize")

variable_feature <- rownames(pica_serica_brain_obj)

pica_serica_brain_obj <- ScaleData(pica_serica_brain_obj, features = variable_feature, vars.to.regress = c("nCount_RNA"))

options(repr.plot.width = 9, repr.plot.height = 9)
DefaultAssay(pica_serica_brain_obj) <- "integrated"

pica_serica_brain_obj <- RunPCA(pica_serica_brain_obj, assay = "integrated", verbose = T)

pica_serica_brain_obj <- FindNeighbors(pica_serica_brain_obj, dims = 1:40, reduction = "pca")

library(Seurat)
library(dplyr)

pica_serica_brain_obj <- RunUMAP(pica_serica_brain_obj, dims = 1:40, verbose = TRUE)

cluster_results <- list()

for (i in c(0.3,0.6,0.9,1,1.2,1.5, 1.8, 2)) {
  pica_serica_brain_obj <- FindClusters(pica_serica_brain_obj, resolution = i)

  res_col_name <- paste0("integrated_snn_res.", i)
  new_col_name <- paste0("pica_serica_Tele_", res_col_name)
  colnames(pica_serica_brain_obj@meta.data)[colnames(pica_serica_brain_obj@meta.data) == res_col_name] <- new_col_name

  cluster_results[[paste0("resolution_", i)]] <- pica_serica_brain_obj

  plot <- DimPlot(pica_serica_brain_obj, reduction = "umap", label = TRUE) +
    labs(title = paste0("Resolution: ", i))
  print(plot)
}

pica_serica_brain_obj

dir.create("/data/work/pica_serica/data", recursive = TRUE, showWarnings = FALSE)
saveRDS(pica_serica_brain_obj, file = '/data/work/pica_serica/data/pica_serica_brain_obj_unannotated.rds')
