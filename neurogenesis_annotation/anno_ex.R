#!/usr/bin/env Rscript

.magpie_script <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  if (length(files)) return(normalizePath(tail(files, 1L)[[1L]]))
  cmd <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(cmd)) stop("Run with Rscript or source this file by path.")
  normalizePath(sub("^--file=", "", cmd[[1L]]))
})
source(file.path(dirname(.magpie_script), "..", "magpie_annotation", "magpie_io.R"), local = TRUE)

library(Seurat)
library(ggplot2)

for (output_dir in c("/data/work/hdWGCNA")) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

combined_ex <- readRDS('/data/work/three_species_ex_obj_individual.rds')

combined_ex

DefaultAssay(combined_ex) <- "RNA"

library("tidyverse")

combined_ex <- .recover_individual(combined_ex)
combined_ex$species <- NA
combined_ex$species[combined_ex$individual == "CHK 051022 F3"] <- "chicken"
combined_ex$species[combined_ex$individual == "CHK 170719 F3"] <- "chicken"
combined_ex$species[combined_ex$individual == "CHK 170719 F4"] <- "chicken"
combined_ex$species[combined_ex$individual == "CHK 170719 M1"] <- "chicken"
combined_ex$species[combined_ex$individual == "CHK 170719 M2"] <- "chicken"

combined_ex$species[combined_ex$individual == "pica_adult"] <- "pica_serica"
combined_ex$species[combined_ex$individual == "pica_juvenile"] <- "pica_serica"
combined_ex$species[combined_ex$individual == "ZF2"] <- "zebra_finch"
combined_ex$species[combined_ex$individual == "sample_1_whole_telencephalon"] <- "chicken"
combined_ex$species[combined_ex$individual == "sample_2_coronal_section"] <- "chicken"
combined_ex$species[combined_ex$individual == "ZF1"] <- "zebra_finch"
if (anyNA(combined_ex$species)) {
  .unknown_ids <- unique(as.character(combined_ex$individual[is.na(combined_ex$species)]))
  warning("Unmapped individual IDs, retained under the original state selection: ",
          paste(.unknown_ids, collapse = ", "), ". Check specimen provenance before pooling.")
}

combined_ex_three_species <- subset(
  combined_ex,
  subset = species %in% c("chicken","pica_serica","zebra_finch")
)

species_colors <- c(
'pica_serica' = '#F5B3CC',
'chicken' = '#F8BA9E',
'zebra_finch' = '#EE5D7F'
)

combined_ex_IMNs <- subset(
  combined_ex,
  subset = seurat_clusters %in% c(6, 11, 27)
)

combined_ex_IMNs$celltype_final <- "IMNs"

table(combined_ex_IMNs$seurat_clusters)
table(combined_ex_IMNs$celltype_final)

saveRDS(combined_ex_IMNs, file = '/data/work/hdWGCNA/combined_ex_IMNs.rds')

head(combined_ex_IMNs@meta.data)

.export_plot <- DimPlot(
  combined_ex_three_species,
  reduction = "umap",
  group.by = "species",

  label = FALSE,
  repel = TRUE,
  cols = species_colors,
  pt.size = 1
)
ggsave(plot = .export_plot, "/data/work/combined_ex_three_species.png",bg = "transparent", dpi=600, width =6.5, height = 6)

DimPlot(
  combined_ex_three_species,
  reduction = "umap",
  group.by = "species",
  label = TRUE,
  repel = TRUE,
  cols = species_colors,
  pt.size = 1
)

library(Seurat)
library(dplyr)
library(pheatmap)
library(ggplot2)

meta_df <- combined_ex@meta.data %>%
  dplyr::select(seurat_clusters, celltype) %>%
  dplyr::filter(
    !is.na(seurat_clusters),
    !is.na(celltype)
  )

dim(meta_df)
table(meta_df$seurat_clusters)
table(meta_df$celltype)

tab_count <- table(
  cluster = meta_df$seurat_clusters,
  Celltype = meta_df$celltype
)

tab_count

pheatmap(
  tab_count,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = TRUE,
  fontsize_number = 8,
   width = 6,
  height = 8,
  color = colorRampPalette(c("white","#D2E0EC","#998AAD", "#441F47"))(100),
  angle_col = 45,
 filename = "/data/work/EX_cluster_hecker_anno.pdf",
  main = "Overlap between cluster and hecker anno"
)

tab_col_prop <- prop.table(tab_count, margin = 2)
tab_col_prop[is.na(tab_col_prop)] <- 0

pheatmap(
  tab_col_prop,
 color = colorRampPalette(c("white","#D2E0EC","#998AAD", "#441F47"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 10,
  fontsize_number = 7,
  angle_col = 45,
  main = "Column-normalized Overlap between cluster and hecker anno"
)

table(combined_ex$seurat_clusters, combined_ex$celltype, useNA = "ifany")

table(combined_ex$seurat_clusters, combined_ex$stage, useNA = "ifany")

p1 <- DimPlot(
  combined_ex,
  reduction = "umap",
  group.by = "species",
    raster=FALSE,

  pt.size = 0.3
) + ggtitle("CCA integrated UMAP by species")

options(repr.plot.width = 15, repr.plot.height = 9)

p1

if ("CHOIR_clusters_0.05" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "CHOIR_clusters_0.05",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: CHOIR_clusters_0.05.")
}

if ("CHOIR_clusters_0.05" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "CHOIR_clusters_0.05",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: CHOIR_clusters_0.05.")
}

if ("anno_level_3" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "anno_level_3",
    label = TRUE,
    repel = TRUE,
      raster=FALSE,

    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: anno_level_3.")
}

if ("anno_level_3" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "anno_level_3",
    label = TRUE,
    repel = TRUE,
      raster=FALSE,

    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: anno_level_3.")
}

if ("stage" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "stage",
    label = TRUE,
    repel = TRUE,
      raster=FALSE,

    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: stage.")
}

if ("anno_level_3" %in% colnames(combined_ex@meta.data)) {
  p2 <- DimPlot(
    combined_ex,
    reduction = "umap",
    group.by = "anno_level_3",
    label = TRUE,
    repel = TRUE,
      raster=TRUE,

    pt.size =1
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2
} else {
  warning("Diagnostic skipped. Missing field: anno_level_3.")
}

p2 <- DimPlot(
  combined_ex,
  reduction = "umap",
  group.by = "celltype",
  label = FALSE,
  repel = TRUE,
    raster=TRUE,

  pt.size =1
)
p2
ggsave(plot = p2, "/data/work/combined_ex_three_species_hecker.png",bg = "transparent", dpi=600, width =8, height = 7)

p2 <- DimPlot(
  combined_ex,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = FALSE,
  repel = TRUE,
    raster=TRUE,

  pt.size = 1
)
p2
ggsave(plot = p2, "/data/work/combined_ex_three_species_cluster.png",bg = "transparent", dpi=600, width =8, height = 7)

p2 <- DimPlot(
  combined_ex_IMNs,
  reduction = "umap",
  group.by = "individual",
  label = TRUE,
  repel = TRUE,
    raster=FALSE,

  pt.size = 0.3
) + ggtitle("UMAP by prefixed CHOIR clusters")
p2
