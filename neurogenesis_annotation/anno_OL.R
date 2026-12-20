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

for (output_dir in c("/data/work/plot", "/data/work/hdWGCNA", "/data/work/scenic/hecker")) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

combined_OL <- readRDS('/data/work/three_species_OL_obj_individual.rds')

combined_OL@meta.data

combined_OL <- .recover_individual(combined_OL)
combined_OL$species <- NA
combined_OL$species[combined_OL$individual == "CHK 051022 F3"] <- "chicken"
combined_OL$species[combined_OL$individual == "CHK 170719 F3"] <- "chicken"
combined_OL$species[combined_OL$individual == "CHK 170719 F4"] <- "chicken"
combined_OL$species[combined_OL$individual == "CHK 170719 M1"] <- "chicken"
combined_OL$species[combined_OL$individual == "CHK 170719 M2"] <- "chicken"

combined_OL$species[combined_OL$individual == "pica_adult"] <- "pica_serica"
combined_OL$species[combined_OL$individual == "pica_juvenile"] <- "pica_serica"
combined_OL$species[combined_OL$individual == "ZF2"] <- "zebra_finch"
combined_OL$species[combined_OL$individual == "sample_1_whole_telencephalon"] <- "chicken"
combined_OL$species[combined_OL$individual == "sample_2_coronal_section"] <- "chicken"
combined_OL$species[combined_OL$individual == "ZF1"] <- "zebra_finch"
if (anyNA(combined_OL$species)) {
  .unknown_ids <- unique(as.character(combined_OL$individual[is.na(combined_OL$species)]))
  warning("Unmapped individual IDs, retained under the original state selection: ",
          paste(.unknown_ids, collapse = ", "), ". Check specimen provenance before pooling.")
}

species_colors <- c(
'pica_serica' = '#F5B3CC',
'chicken' = '#F8BA9E',
'zebra_finch' = '#EE5D7F'
)

DimPlot(
  combined_OL,
  reduction = "umap",
  group.by = "species",
  pt.size = 0.3
)

combined_OL_three_species <- subset(
  combined_OL,
  subset = species %in% c("chicken","pica_serica","zebra_finch")
)

combined_OL_chicken <- subset(
  combined_OL,
  subset = species %in% c("chicken")
)

combined_OL_three_species

cell_to_keep <- c("4","5")

NB_cells <- subset(combined_OL, subset = seurat_clusters %in% cell_to_keep)

table(NB_cells$seurat_clusters)

NB_cells$celltype_final <- "NB"

table(NB_cells$celltype_final)

stopifnot(setequal(as.character(NB_cells$seurat_clusters), cell_to_keep))
saveRDS(NB_cells, file = '/data/work/hdWGCNA/NB_fourspecies.rds')

if ("--export-hecker" %in% commandArgs(trailingOnly = TRUE)) {
  message("Optional Hecker subset inferred from sample IDs in anno_ast.R. Verify the source mapping.")
  NB_hecker <- subset(NB_cells, subset = individual %in% c("sample_2_coronal_section", "sample_1_whole_telencephalon"))

  NB_hecker@meta.data

  saveRDS(NB_hecker, file = '/data/work/scenic/hecker/NB_hecker.rds')
}

DimPlot(
  combined_OL_three_species,
  reduction = "umap",
  group.by = "species",
    raster=FALSE,
  label = FALSE,
  repel = TRUE,
  cols = species_colors,
  pt.size = 0.7
)

.export_plot <- DimPlot(
  combined_OL_three_species,
  reduction = "umap",
  group.by = "species",
  label = FALSE,
  repel = TRUE,
  cols = species_colors,
  pt.size = 1
)
ggsave(plot = .export_plot, "/data/work/combined_OL_three_species.png",bg = "transparent", dpi=600, width =6.5, height = 6)

species_colors

p2 <- DimPlot(
  NB_cells,
  reduction = "umap",
  group.by = "individual",
  label = TRUE,
  repel = TRUE,
    raster=FALSE,

  pt.size = 0.3
) + ggtitle("UMAP by prefixed CHOIR clusters")
p2

table(NB_cells$individual)

NB_cells@meta.data

if ("celltype" %in% colnames(combined_OL@meta.data)) {
  DimPlot(
    combined_OL,
    reduction = "umap",
    group.by = "celltype",
      label = TRUE,
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: celltype.")
}

.export_plot <- DimPlot(
  combined_OL_three_species,
  reduction = "umap",
  group.by = "seurat_clusters",
    label = FALSE,
  pt.size = 0.7
)
ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species_nolabel.png",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- DimPlot(
  combined_OL_three_species,
  reduction = "umap",
  group.by = "seurat_clusters",
    label = TRUE,
  pt.size = 0.7
)
ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species.png",bg = "transparent", dpi=600, width =6.5, height = 6)

levels(combined_OL_three_species$seurat_clusters)

combined_OL_three_species$celltype_annot <- NA

combined_OL_three_species$celltype_annot[combined_OL_three_species$seurat_clusters %in% c("5","4")] <- "Neuroblast"

combined_OL_three_species$celltype_annot[combined_OL_three_species$seurat_clusters %in% c("0","3","7", "10","14", "15")] <- "OL"

combined_OL_three_species$celltype_annot[combined_OL_three_species$seurat_clusters %in% c("8", "11")] <- "IOL"

combined_OL_three_species$celltype_annot[combined_OL_three_species$seurat_clusters %in% c("1","2", "6", "9", "12","13","16")] <- "OPC"

combined_OL_three_species$celltype_annot <- factor(combined_OL_three_species$celltype_annot)

table(combined_OL_three_species$seurat_clusters, combined_OL_three_species$celltype_annot)

DimPlot(combined_OL_three_species, group.by = "celltype_annot", label = TRUE, repel = TRUE)

cell_colors <- c(
'Astro/ependymal' = '#FF6B95',
'Excitatory' = '#e1a4c6',
'Inh_CGE_like' = '#B2E5FB',
'Inh_LGE_like' = '#F6C418',
'Inh_MGE_like' = '#c7deef',
'IOL' = '#E45A5F',
'MGL' = '#edeaa4',
'OL' = '#F19294',
'OPC' = '#684797',
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'IMNs' = '#F0C889',
'Neuroblast' = '#B5D9CD',
'Others' = '#C6E25C'
)

.export_plot <- DimPlot(combined_OL_three_species, group.by = "celltype_annot",  cols = cell_colors, label = FALSE, repel = TRUE)
ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species_celltype_annot.png",bg = "transparent", dpi=600, width =6.5, height = 6)

library("tidyverse")
library("cowplot")
library("patchwork")

DefaultAssay(combined_OL)  <- "RNA"

Idents(combined_OL) <- combined_OL$`seurat_clusters`
combined_OL.markers <- FindAllMarkers(combined_OL, only.pos = TRUE)
markers <- combined_OL.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC >0.5) %>%
    dplyr::filter(p_val_adj <0.05)
write.csv(markers, file = "/data/work/combined_OL_DEG.csv")

if ("CHOIR_clusters_0.05" %in% colnames(combined_OL@meta.data)) {
  DimPlot(
    combined_OL,
    reduction = "umap",
    group.by = "CHOIR_clusters_0.05",
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: CHOIR_clusters_0.05.")
}

if ("class" %in% colnames(combined_OL@meta.data)) {
  DimPlot(
    combined_OL,
    reduction = "umap",
    group.by = "class",
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: class.")
}

if ("stage" %in% colnames(combined_OL_three_species@meta.data)) {
  DimPlot(
    combined_OL_three_species,
    reduction = "umap",
    group.by = "stage",
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: stage.")
}

if ("anno_level_1" %in% colnames(combined_OL_three_species@meta.data)) {
  DimPlot(
    combined_OL_three_species,
    reduction = "umap",
    group.by = "anno_level_1",
    pt.size = 0.5
  )
} else {
  warning("Diagnostic skipped. Missing field: anno_level_1.")
}

if ("stage" %in% colnames(combined_OL@meta.data)) {
  DimPlot(
    combined_OL,
    reduction = "umap",
    group.by = "stage",
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: stage.")
}

if ("mosttype" %in% colnames(combined_OL_three_species@meta.data)) {
  DimPlot(
    combined_OL_three_species,
    reduction = "umap",
    group.by = "mosttype",
    pt.size = 0.8
  )
} else {
  warning("Diagnostic skipped. Missing field: mosttype.")
}

if ("sex" %in% colnames(combined_OL@meta.data)) {
  DimPlot(
    combined_OL,
    reduction = "umap",
    group.by = "sex",
    pt.size = 0.3
  )
} else {
  warning("Diagnostic skipped. Missing field: sex.")
}

library(dplyr)

meta <- combined_OL@meta.data

meta %>%
  filter(seurat_clusters %in% c(4,5)) %>%
  group_by(seurat_clusters, species) %>%
  summarise(n = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n / sum(n)) %>%
  arrange(seurat_clusters, desc(prop))

library(ggplot2)

meta %>%
  filter(seurat_clusters %in% c(4,5)) %>%
  count(seurat_clusters, species) %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n/sum(n)) %>%
  ggplot(aes(x = factor(seurat_clusters), y = prop, fill = species)) +
  geom_bar(stat = "identity") +
  labs(x = "Cluster", y = "Proportion") +
  theme_classic()

FindMarkers(combined_OL, ident.1 = 4, ident.2 = 8)

FeaturePlot(combined_OL, features = c("PDGFRA","VCAN","TCF7L2","BCAS1","ENPP6","MYRF","PLP1","MBP"))

DefaultAssay(combined_OL_three_species) <- "RNA"

FeaturePlot(combined_OL, features = c("DCX"))

FeaturePlot(combined_OL, features = c("SLC17A6"))

FeaturePlot(combined_OL, features = c("STMN2"))

FeaturePlot(combined_OL, features = c("TUBB3"))

.export_plot <- FeaturePlot(combined_OL_three_species, features = c("PLP1"))
ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species_PLP1.png",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(combined_OL_three_species, features = c("VCAN"))
ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species_VCAN.png",bg = "transparent", dpi=600, width =6.5, height = 6)

FeaturePlot(combined_OL, features = c("NEUROD1"))

combined_OL_three_species

DimPlot(
  combined_OL_three_species,
  reduction = "umap",
  group.by = "seurat_clusters",
    label = TRUE,
  pt.size = 0.7
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "MYT1"
  ),

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "SLC17A6","TOP2A","EPHA5","VCAN"
  ), group.by = "celltype_annot",

  pt.size = 0
)

DefaultAssay(combined_OL_three_species)  <- "RNA"

.export_plot <- VlnPlot(
  combined_OL_three_species,
  features = c(
    "SLC17A6","SNAP25","EPHA5","SOX10","VCAN","PDGFRA"
  ), group.by = "celltype_annot",

  pt.size = 0,cols = cell_colors
)

ggsave(plot = .export_plot, "/data/work/plot/combined_OL_three_species_NB_marker.pdf",bg = "transparent", dpi=600, width =10, height = 8)

combined_OL_pica <- subset(
  combined_OL_three_species,
  subset = species %in% c("pica_serica")
)

combined_OL_zebra_finch <- subset(
  combined_OL_three_species,
  subset = species %in% c("zebra_finch")
)

table(combined_OL_pica$celltype_annot)

table(combined_OL_pica$stage)

table(combined_OL_zebra_finch$mosttype)

library(dplyr)

prop_df <- combined_OL_zebra_finch@meta.data %>%
  group_by(celltype_annot, mosttype) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(celltype_annot) %>%
  mutate(prop = count / sum(count) * 100) %>%
  arrange(celltype_annot, mosttype)

print(prop_df)

library(dplyr)

prop_df <- combined_OL_pica@meta.data %>%
  group_by(seurat_clusters, stage) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(seurat_clusters) %>%
  mutate(prop = count / sum(count) * 100) %>%
  arrange(seurat_clusters, stage)

print(prop_df)

prop_df

library(dplyr)

prop_df <- combined_OL_pica@meta.data %>%
  group_by(celltype_annot, anno_level_1) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(celltype_annot) %>%
  mutate(prop = count / sum(count) * 100) %>%
  arrange(celltype_annot, anno_level_1)

print(prop_df)

library(dplyr)

prop_df <- combined_OL_pica@meta.data %>%
  group_by(celltype_annot, stage) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(celltype_annot) %>%
  mutate(prop = count / sum(count) * 100) %>%
  arrange(celltype_annot, stage)

print(prop_df)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "KIF26A"
  ), group.by = "celltype_annot",

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "SOX4"
  ), group.by = "celltype_annot",

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "EPHA5"
  ), group.by = "celltype_annot",

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "VCAN"
  ), group.by = "celltype_annot",

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "VCAN"
  ), group.by = "celltype_annot",

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "SLC17A6"
  ),

  pt.size = 0
)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "ELAVL4"
  ), group.by = "celltype_annot",

  pt.size = 0
)

neuro_associated_genes <- c("DCX","STMN2","TUBB3","ELAVL4","NEUROD1","NEUROD2","SLC17A6","RBFOX3","SNAP25","SYT1")

neuro_associated_genes <- intersect(neuro_associated_genes, rownames(combined_OL_three_species))

combined_OL_three_species <- AddModuleScore(
  combined_OL_three_species,
  features = list(neuro_associated_genes),
  name = "neuro_associated_Score"
)

opc_genes        <- c("PDGFRA","VCAN")
ol_diff_genes    <- c("BCAS1","ENPP6","PLP1","MBP")

opc_genes        <- intersect(opc_genes, rownames(combined_OL_three_species))
ol_diff_genes    <- intersect(ol_diff_genes, rownames(combined_OL_three_species))

opc_genes
ol_diff_genes

combined_OL_three_species <- AddModuleScore(
  combined_OL_three_species,
  features = list(opc_genes),
  name = "OPC_Score"
)

combined_OL_three_species <- AddModuleScore(
  combined_OL_three_species,
  features = list(ol_diff_genes),
  name = "OL_diff_Score"
)

options(repr.plot.width = 15, repr.plot.height = 9)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "OPC_Score1",
    "OL_diff_Score1",
    "neuro_associated_Score1"
  ),
  group.by = "celltype_annot",
  pt.size = 0,
  ncol = 3
)

library(ggplot2)
library(ggpubr)

vln_data <- FetchData(combined_OL_three_species, vars = c("celltype_annot", "OPC_Score1"))

p1 <- ggplot(data = vln_data, aes(x = celltype_annot, y = OPC_Score1, fill = celltype_annot)) +
  geom_violin(width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "celltype_annot", y = "OPC_Score1") +
  geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
  theme_classic() +
  theme(legend.position = "none") +
  stat_compare_means(
    comparisons = list(
      c("IOL", "Neuroblast"),
      c("IOL", "OL"),
      c("IOL", "OPC"),
      c("Neuroblast", "OL"),
      c("Neuroblast", "OPC"),
      c("OL", "OPC")
    ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5
  )

ggsave("/data/work/plot/OPC_Score1_ggplot2.pdf", p1, width = 5, height = 3.5)

library(ggplot2)
library(ggpubr)

vln_data <- FetchData(combined_OL_three_species, vars = c("celltype_annot", "OL_diff_Score1"))

p1 <- ggplot(data = vln_data, aes(x = celltype_annot, y = OL_diff_Score1, fill = celltype_annot)) +
  geom_violin(width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "celltype_annot", y = "OL_diff_Score1") +
  geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
  theme_classic() +
  theme(legend.position = "none") +
  stat_compare_means(
    comparisons = list(
      c("IOL", "Neuroblast"),
      c("IOL", "OPC"),
      c("OL", "OPC")
    ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5
  )

ggsave("/data/work/plot/OL_diff_Score1_ggplot2.pdf", p1, width = 5, height = 3.5)

library(ggplot2)
library(ggpubr)

vln_data <- FetchData(combined_OL_three_species, vars = c("celltype_annot", "neuro_associated_Score1"))

p1 <- ggplot(data = vln_data, aes(x = celltype_annot, y = neuro_associated_Score1, fill = celltype_annot)) +
  geom_violin(width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "celltype_annot", y = "neuro_associated_Score1") +
  geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
  theme_classic() +
  theme(legend.position = "none") +
  stat_compare_means(
    comparisons = list(
      c("IOL", "Neuroblast"),
      c("IOL", "OL"),
      c("IOL", "OPC"),
      c("Neuroblast", "OL"),
      c("Neuroblast", "OPC"),
      c("OL", "OPC")
    ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5
  )

ggsave("/data/work/plot/neuro_associated_Score1_ggplot2.pdf", p1, width = 5, height = 3.5)

p1 <- ggplot()
vln_data <- FetchData(combined_OL_three_species, vars = c("celltype_annot", "neuro_associated_Score1"))

p1 <- p1 + geom_violin(data = vln_data, aes(x = celltype_annot, y = neuro_associated_Score1, fill = celltype_annot), width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "neuro_associated_Score1", y = "OL_diff_Score1")

p1 <- p1 + geom_boxplot(data = vln_data, aes(x = celltype_annot, y = neuro_associated_Score1, fill = celltype_annot),
                        width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
  theme_classic()+ theme(legend.position = "none")

ggsave(plot = p1, "/data/work/plot/neuro_associated_Score1_ggplot2_plain.pdf", width =5, height = 3)

VlnPlot(
  combined_OL_three_species,
  features = c(
    "OPC_Score1",
    "OL_diff_Score1",
    "neuro_associated_Score1"
  ),
  group.by = "celltype_annot",
  pt.size = 0,
  ncol = 3
)
