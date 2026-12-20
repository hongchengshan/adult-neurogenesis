#!/usr/bin/env Rscript

.magpie_script <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  if (length(files)) return(normalizePath(tail(files, 1L)[[1L]]))
  cmd <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(cmd)) stop("Run with Rscript or source this file by path.")
  normalizePath(sub("^--file=", "", cmd[[1L]]))
})
source(file.path(dirname(.magpie_script), "..", "magpie_annotation", "magpie_io.R"), local = TRUE)


.script_file <- local({
  sourced <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  if (length(sourced)) return(normalizePath(tail(sourced, 1)[[1]]))
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(arg)) stop("Run with Rscript or source this file by path.", call. = FALSE)
  normalizePath(sub("^--file=", "", arg[[1]]))
})
source(file.path(dirname(.script_file), "trajectory_runtime.R"))

library(dplyr)
library(ggplot2)
library(grid)
ensure_output_parent("/data/work/plot/combined_NSC_three_species.png")

CytoTRACE2_Relative <- read.csv('/data/work/cytotrace2/Tel_Glu_dev_CytoTRACE2_Relative.csv',
                               header = TRUE, sep = ",")

preKNN_CytoTRACE2_Score <- read.csv('/data/work/cytotrace2/Tel_Glu_dev_preKNN_CytoTRACE2_Score.csv',
                               header = TRUE, sep = ",")

head(preKNN_CytoTRACE2_Score)

head(CytoTRACE2_Relative)

library("Seurat")

Tel_Glu <- .magpie_metadata(readRDS('/data/work/combined_neurogenesis_three_species_label_transfer.rds'))

Tel_Glu$CytoTRACE2_Relative <- align_score_table(CytoTRACE2_Relative, "result_sce.CytoTRACE2_Relative", colnames(Tel_Glu))

Tel_Glu$preKNN_CytoTRACE2_Score <- align_score_table(preKNN_CytoTRACE2_Score, "result_sce.preKNN_CytoTRACE2_Score", colnames(Tel_Glu))

data <- Tel_Glu@meta.data

FeaturePlot(
  Tel_Glu, reduction = "umap",
  features = "preKNN_CytoTRACE2_Score"
)

FeaturePlot(
  Tel_Glu, reduction = "pca",
  features = "preKNN_CytoTRACE2_Score"
)

FeaturePlot(
  Tel_Glu, reduction = "umap",
  features = "CytoTRACE2_Relative"
)

species_colors <- c(
'pica_serica' = '#F5B3CC',
'chicken' = '#F8BA9E',
'zebra_finch' = '#EE5D7F'
)

p_species <- DimPlot(
  Tel_Glu,
  group.by = "species",
     reduction = "pca",
  label = FALSE,
     cols = species_colors,
  repel = TRUE
)
print(p_species)
ggsave("/data/work/plot/combined_NSC_three_species.png",plot = p_species, bg = "transparent", dpi=600, width =6.5, height = 6)

cell_colors <- c(
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'IMNs' = '#F0C889',
'NB' = '#B5D9CD'
)

p_celltypes <- DimPlot(
  Tel_Glu,
  group.by = "celltype_final",
     reduction = "pca",
  label = FALSE,
     cols = cell_colors,
  repel = TRUE
)
print(p_celltypes)
ggsave("/data/work/plot/combined_NSC_celltype_final.png",plot = p_celltypes, bg = "transparent", dpi=600, width =6.5, height = 6)

cell_colors <- c(
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'IMNs' = '#F0C889',
'NB' = '#B5D9CD'
)

cell_colors <- c(
"Ex_diff_ipc" = '#fef6ae',
"Ex_PCs" = '#f8a19c',
"HyperP" = '#9bdcf8',
"medialP/ArcoP" = '#f07590',
"MesoP" = '#aad2ae',
"MesoP/HyperP_diff" = '#7bbcad',
"NidoP" = '#bd9bc4',
"Unknown" = '#e9d6eb'
)

DimPlot(
  Tel_Glu,
  group.by = "predicted.id",
     reduction = "umap",
     cols = cell_colors,
  label = TRUE,
  repel = TRUE
)

DimPlot(
  Tel_Glu,
  group.by = "predicted.id",
     reduction = "umap",
  label = TRUE,
  repel = TRUE
)

Tel_Glu$anno_level_1 <- ifelse(Tel_Glu$celltype_final == "IMNs",
                             as.character(Tel_Glu$integrated_snn_res.0.8),
                             as.character(Tel_Glu$celltype_final))

DimPlot(
  Tel_Glu,
  group.by = "anno_level_1",
     reduction = "umap",
  label = TRUE,
  repel = TRUE
)

DefaultAssay(Tel_Glu) <- "RNA"

library("tidyverse")
library("cowplot")
library("patchwork")

table(Tel_Glu$`celltype_final`)

table(Tel_Glu$`anno_level_1`)

cluster_counts <- table(Tel_Glu$anno_level_1)

clusters_to_remove <- names(cluster_counts[cluster_counts < 100])

if (length(clusters_to_remove) > 0) {
  Tel_Glu <- subset(Tel_Glu, subset = anno_level_1 %in% clusters_to_remove, invert = TRUE)
}

table(Tel_Glu$`anno_level_1`)

Idents(Tel_Glu) <- Tel_Glu$`anno_level_1`
Tel_Glu.markers <- FindAllMarkers(Tel_Glu, only.pos = TRUE)
markers <- Tel_Glu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC >0.5) %>%
    dplyr::filter(p_val_adj <0.05)
write.csv(markers, file = "/data/work/bird_IMNs_recluster_DEG.csv")

DimPlot(
  Tel_Glu,
  group.by = "integrated_snn_res.0.8",
     reduction = "umap",
  label = TRUE,
  repel = TRUE
)

FeaturePlot(
  Tel_Glu,
  features = "DACH2"
)

FeaturePlot(
  Tel_Glu,
  features = "SATB2",cols = c("lightgrey" ,"#DE1F1F")
)

FeaturePlot(
  Tel_Glu,
  features = "KIAA1217"
)

FeaturePlot(
  Tel_Glu,
  features = "SCUBE1"
)

cell_colors <- c(
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'IMNs' = '#F0C889',
'NB' = '#B5D9CD'
)

RidgePlot <-  ggplot(data, aes(x = CytoTRACE2_Relative, y = celltype_final)) +
  ggridges::geom_density_ridges(aes(fill = celltype_final),alpha = 0.8, show.legend = FALSE) +
   annotate("text", x = 1.12, y = 0, label = "Less diff.", size = 4.2, hjust = 0) +
   annotate("segment", x = 0.88, xend = 1.12, y = 0.5, yend = 0.5, color = "black",
            linewidth = 0.6, arrow = arrow(type = "open", length = unit(0.1, "inches"))
   ) +
   annotate("text", x = -0.12, y = 0, label = "More diff.", size = 4.2, hjust = 1) +
   annotate("segment", x = 0.12, xend = -0.12, y = 0.5, yend = 0.5, color = "black",
            linewidth = 0.6, arrow = arrow(type = "open", length = unit(0.1, "inches"))
   ) +
   annotate("text", x = 0.5, y = 0.2, label = "CytoTRACE", size = 4.2, hjust = 0.5) +

  scale_x_reverse() +
  scale_y_discrete(expand = c(add = c(0, 0))) +
  labs(x = '',
       y = '') +
scale_y_discrete(expand = c(add = c(0, 0)), limits = rev(levels(data$celltype_final)))+
  ggridges::theme_ridges(grid = F)  +
  scale_fill_manual(values = cell_colors)+
  theme(legend.position = "none",
        axis.text.y = element_text(size = 14),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"))
print(RidgePlot)
ggsave("/data/work/RidgePlot_cytotrace.pdf",plot = RidgePlot, bg = "transparent", width =6, height =7)

RidgePlot <-  ggplot(data, aes(x = CytoTRACE2_Relative, y = integrated_snn_res.0.8)) +
  ggridges::geom_density_ridges(aes(fill = integrated_snn_res.0.8),alpha = 0.8, show.legend = FALSE) +
   annotate("text", x = 1.12, y = 0, label = "Less diff.", size = 4.2, hjust = 0) +
   annotate("segment", x = 0.88, xend = 1.12, y = 0.5, yend = 0.5, color = "black",
            linewidth = 0.6, arrow = arrow(type = "open", length = unit(0.1, "inches"))
   ) +
   annotate("text", x = -0.12, y = 0, label = "More diff.", size = 4.2, hjust = 1) +
   annotate("segment", x = 0.12, xend = -0.12, y = 0.5, yend = 0.5, color = "black",
            linewidth = 0.6, arrow = arrow(type = "open", length = unit(0.1, "inches"))
   ) +
   annotate("text", x = 0.5, y = 0.2, label = "CytoTRACE", size = 4.2, hjust = 0.5) +

  scale_x_reverse() +
  scale_y_discrete(expand = c(add = c(0, 0))) +
  labs(x = '',
       y = '') +
scale_y_discrete(expand = c(add = c(0, 0)), limits = rev(levels(data$integrated_snn_res.0.8)))+
  ggridges::theme_ridges(grid = F) +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 14),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"))
print(RidgePlot)
ggsave("/data/work/RidgePlot_cytotrace_cluster.pdf",plot = RidgePlot, bg = "transparent", width =6, height =9)
