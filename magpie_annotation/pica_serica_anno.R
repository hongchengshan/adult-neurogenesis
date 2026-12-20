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

for (directory in c("/data/work/hecker", "/data/work/pica_serica", "/data/output")) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

if ("--local" %in% commandArgs(trailingOnly = TRUE)) {
  pica_serica_brain_obj <- .magpie_metadata(readRDS(.magpie_input("/data/work/pica_serica/data/pica_serica_brain_obj_unannotated.rds")))
} else {
  pica_serica_brain_obj <- .magpie_metadata(readRDS(.magpie_input('/data/input/Files/data_transfer/shanhongcheng/shanhongcheng/hecker/pica_serica_brain_obj_unannotated.rds')))
}

library(clustree)

library("tidyverse")
library("cowplot")
library("patchwork")

DefaultAssay(pica_serica_brain_obj)  <- "RNA"

Idents(pica_serica_brain_obj) <- pica_serica_brain_obj$`pica_serica_Tele_integrated_snn_res.0.9`
pica_serica_brain_obj.markers <- FindAllMarkers(pica_serica_brain_obj, only.pos = TRUE)
markers <- pica_serica_brain_obj.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC >0.5) %>%
    dplyr::filter(p_val_adj <0.05)
write.csv(markers, file = "/data/work/pica_serica_brain_obj_DEG_filtered.csv")

markers <- pica_serica_brain_obj.markers
write.csv(markers, file = "/data/work/pica_serica_brain_obj_DEG.csv")

pica_serica_brain_obj$new_celltype <- Idents(pica_serica_brain_obj)

Idents(pica_serica_brain_obj)<-pica_serica_brain_obj$new_celltype

library(Seurat)

cluster_col <- "pica_serica_Tele_integrated_snn_res.0.9"

cluster_col %in% colnames(pica_serica_brain_obj@meta.data)

clusters <- as.character(pica_serica_brain_obj@meta.data[[cluster_col]])

celltype_anno <- rep("Excitatory", length(clusters))

celltype_anno[clusters %in% c("17")] <- "Oligo"
celltype_anno[clusters %in% c("37")] <- "IOL"
celltype_anno[clusters %in% c("2")]  <- "OPC"
celltype_anno[clusters %in% c("34")] <- "OPC(NB)"
celltype_anno[clusters %in% c("24")] <- "Astroependymal"
celltype_anno[clusters %in% c("29", "10", "0", "42", "35")] <- "Astrocyte"
celltype_anno[clusters %in% c("23", "36")] <- "Vasc"
celltype_anno[clusters %in% c("16", "40")] <- "Micro"
celltype_anno[clusters %in% c("27")] <- "Mural"
celltype_anno[clusters %in% c("41", "43", "44", "39")] <- "unknown"
celltype_anno[clusters %in% c("28")] <- "LAMP5_inh"
celltype_anno[clusters %in% c("7")]  <- "PVALB_inh"
celltype_anno[clusters %in% c("14")] <- "SST_inh"
celltype_anno[clusters %in% c("25")] <- "ST18_inh"
celltype_anno[clusters %in% c("3","32", "18")] <- "ADARB2_inh"
celltype_anno[clusters %in% c("12", "15", "38")] <- "PCP4_inh"

pica_serica_brain_obj$anno_level_1 <- celltype_anno

table(pica_serica_brain_obj$anno_level_1)
table(pica_serica_brain_obj@meta.data[[cluster_col]], pica_serica_brain_obj$anno_level_1)

library(Seurat)

cluster_col <- "pica_serica_Tele_integrated_snn_res.0.9"

cluster_col %in% colnames(pica_serica_brain_obj@meta.data)

clusters <- as.character(pica_serica_brain_obj@meta.data[[cluster_col]])

celltype_anno <- rep("Excitatory", length(clusters))

celltype_anno[clusters %in% c("17")] <- "OL"
celltype_anno[clusters %in% c("37")] <- "IOL"
celltype_anno[clusters %in% c("2")]  <- "OPC"
celltype_anno[clusters %in% c("34")] <- "OPC"
celltype_anno[clusters %in% c("24")] <- "Astro/ependymal"
celltype_anno[clusters %in% c("29", "10", "0", "42", "35")] <- "Astro/ependymal"
celltype_anno[clusters %in% c("23", "36")] <- "Others"
celltype_anno[clusters %in% c("16", "40")] <- "MGL"
celltype_anno[clusters %in% c("27")] <- "Others"
celltype_anno[clusters %in% c("41", "43", "44", "39")] <- "Others"
celltype_anno[clusters %in% c("28")] <- "Inh_CGE_like"
celltype_anno[clusters %in% c("7")]  <- "Inh_MGE_like"
celltype_anno[clusters %in% c("14")] <- "Inh_MGE_like"
celltype_anno[clusters %in% c("25")] <- "Inh_MGE_like"
celltype_anno[clusters %in% c("3","32", "18")] <- "Inh_CGE_like"
celltype_anno[clusters %in% c("12", "15", "38")] <- "Inh_LGE_like"

pica_serica_brain_obj$new_celltype <- celltype_anno

table(pica_serica_brain_obj$new_celltype)
table(pica_serica_brain_obj@meta.data[[cluster_col]], pica_serica_brain_obj$new_celltype)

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
'Others' = '#C6E25C'
)

stage_colors <- c(
   'Juvenile'= '#D3E2B7',
    'Adult' = '#D55D4C'
)

library(ggalluvial)

colnames(pica_serica_brain_obj@meta.data)

options(repr.plot.width = 15, repr.plot.height = 15)

clustree(pica_serica_brain_obj@meta.data, prefix = "pica_serica_Tele_integrated_snn_res.")

options(repr.plot.width = 15, repr.plot.height = 9)

DimPlot(pica_serica_brain_obj, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="sample", alpha = 0.9)

pica_serica_brain_obj

table(pica_serica_brain_obj$sample)

pica_serica_brain_obj$stage <- ifelse(
  pica_serica_brain_obj$sample %in% c("yaWulst", "yaHp", "yaDVR"),
  "Juvenile",
  "Adult"
)

table(pica_serica_brain_obj$sample, pica_serica_brain_obj$stage)
table(pica_serica_brain_obj$stage)

library(dplyr)

pica_serica_brain_obj$region <- ifelse(grepl("DVR",  pica_serica_brain_obj$sample, ignore.case = TRUE), "DVR",
                              ifelse(grepl("Hp",   pica_serica_brain_obj$sample, ignore.case = TRUE), "Hp",
                              ifelse(grepl("Wulst", pica_serica_brain_obj$sample, ignore.case = TRUE), "Wulst", NA)))

table(pica_serica_brain_obj$region)

region_colors <- c(
   'Hp'= '#A4E2C6',
    'Wulst' = '#B0D5DF',
    'DVR' = '#D12920'
)

.export_plot <- DimPlot(pica_serica_brain_obj, group.by = "region",cols = region_colors,alpha = 0.4)
ggsave(plot = .export_plot, "/data/work/hecker/pica_region.png",bg = "transparent", dpi=600, width =6, height = 6)

DimPlot(pica_serica_brain_obj, reduction = "umap", label = FALSE,group.by = "new_celltype",cols = cell_colors)

legend_plot=FeaturePlot(pica_serica_brain_obj, cols = c("lightgrey" ,"#DE1F1F"),
                          order = TRUE,min.cutoff = 0, max.cutoff = 5,alpha = 0.2,
                                  features =  c("SLC17A6"))
ggsave(legend_plot,file="/data/work/hecker/legend_plot.pdf", width =5, height = 5)

gene<-c('SLC17A6','GAD2',
                 'MEIS2',
                  'PCP4',
                  "ADARB2",
                 "SST",
                 "SLC1A3",
                 'PLP1',
                 "VCAN",
                 'CSF1R'
                 )

i=1
plots2=list()

for (i in 1:length(gene)){
  plots2[[i]]=FeaturePlot(pica_serica_brain_obj, cols = c("lightgrey" ,"#DE1F1F"),
                          order = TRUE,min.cutoff = 0, alpha = 0.2,
                                  features = gene[i])+ NoAxes() + NoLegend()
}

library(patchwork)
p1<-wrap_plots(plots2, ncol = 5);p1
ggsave(p1,file="/data/work/hecker/pica_featureplot_total.pdf", width = 20, height = 8)

library(patchwork)
p1<-wrap_plots(plots2, ncol = 5);p1
ggsave(p1,file="/data/work/hecker/pica_featureplot_total.png", width = 20, height = 8)

mainmarkers <- c('SLC17A6','NTS',
                 'GAD1','GAD2',
                 'PCP4','PVALB','SST','ADARB2',
                  'SLC4A4','SLC1A3','AQP4',
                  "SPEF2",
                 'PLP1',
                 "SOX10",
                  "VCAN",
                 'CSF1R'
                 )

DefaultAssay(pica_serica_brain_obj) <- "RNA"

p <- DotPlot(pica_serica_brain_obj, features = mainmarkers, group.by = "new_celltype", scale = TRUE) +
  theme(axis.text = element_text(size = 20)) +
  scale_y_discrete(limits = rev(c('Excitatory', 'Inh_LGE_like', 'Inh_MGE_like', 'Inh_CGE_like', 'Astro/ependymal',
                                  'OL','IOL', 'OPC', 'MGL'))) +
  scale_color_gradientn(colors = c('#0571b0', '#92c5de', '#f7f7f7', '#f4a582', '#ca0020')) +
  theme(text = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.key.size = unit(0.5, "inches"),
        axis.text.x = element_text(angle = 90,vjust = 0.5, hjust = 1))

p
ggsave(plot = p, "/data/work/hecker/pica_dotplot.pdf", width = 10, height = 5)

.export_plot <- DimPlot(pica_serica_brain_obj, group.by = "stage",cols = stage_colors,alpha = 0.4)
ggsave(plot = .export_plot, "/data/work/hecker/pica_stage_before_factor.png",bg = "transparent", dpi=600, width =6, height = 6)

.export_plot <- DimPlot(pica_serica_brain_obj, label = FALSE, reduction = "umap",split.by ="region", alpha = 0.4,cols = cell_colors)
ggsave(plot = .export_plot, "/data/work/hecker/region_split_umap.png",bg = "transparent", dpi=600, width = 14, height = 5)

pica_serica_brain_obj$stage <- factor(pica_serica_brain_obj$stage, levels = c("Juvenile", "Adult"))

.export_plot <- DimPlot(pica_serica_brain_obj, label = FALSE, reduction = "umap",split.by ="stage", alpha = 0.4,cols = cell_colors)
ggsave(plot = .export_plot, "/data/work/hecker/stage_split_umap.png",bg = "transparent", dpi=600, width = 11, height = 5)

Idents(pica_serica_brain_obj) <- "new_celltype"
table(Idents(pica_serica_brain_obj), pica_serica_brain_obj$region)
Cellratio <- prop.table(table(Idents(pica_serica_brain_obj), pica_serica_brain_obj$region), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("celltype","sample","ratio")
Cellratio$sample <- factor(Cellratio$sample, levels = c( "Hp", "Wulst","DVR"))

Cellratio$celltype <- as.factor(Cellratio$celltype)

.export_plot <- ggplot(Cellratio, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.2, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
ggsave(plot = .export_plot, "/data/work/hecker/pica_region_cell_type_ratio.pdf", width = 5, height = 5)

Idents(pica_serica_brain_obj) <- "new_celltype"
table(Idents(pica_serica_brain_obj), pica_serica_brain_obj$stage)
Cellratio <- prop.table(table(Idents(pica_serica_brain_obj), pica_serica_brain_obj$stage), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("celltype","sample","ratio")
Cellratio$sample <- factor(Cellratio$sample, levels = c("Juvenile", "Adult"))

Cellratio$celltype <- as.factor(Cellratio$celltype)

.export_plot <- ggplot(Cellratio, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.2, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
ggsave(plot = .export_plot, "/data/work/hecker/pica_stage_cell_type_ratio_major.pdf", width = 4.5, height = 5)

pica_serica_brain_obj$new_celltype <- factor(pica_serica_brain_obj$new_celltype, levels =c('Excitatory', 'Inh_LGE_like', 'Inh_MGE_like', 'Inh_CGE_like', 'Astro/ependymal',
                                  'OL','IOL', 'OPC', 'MGL','Others'))

p1 <- ggplot() +
  ylim(0, 5000)

vln_data <- FetchData(pica_serica_brain_obj, vars = c("new_celltype", "nFeature_RNA"))

p1 <- p1 + geom_violin(data = vln_data, aes(x = new_celltype, y = nFeature_RNA, fill = new_celltype), width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "new_celltype", y = "nFeature_RNA")

p1 <- p1 + geom_boxplot(data = vln_data, aes(x = new_celltype, y = nFeature_RNA, fill = new_celltype),
                        width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
  theme_classic()+ theme(legend.position = "none")
ggsave(plot = p1, "/data/work/hecker/pica_nFeature_RNA_ggplot2.pdf", width = 7, height = 4)

p1 <- ggplot() +
  ylim(0, 10000)

vln_data <- FetchData(pica_serica_brain_obj, vars = c("new_celltype", "nCount_RNA"))

p1 <- p1 + geom_violin(data = vln_data, aes(x = new_celltype, y = nCount_RNA, fill = new_celltype), width = 1) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "new_celltype", y = "nCount_RNA")

p1 <- p1 + geom_boxplot(data = vln_data, aes(x = new_celltype, y = nCount_RNA, fill = new_celltype),
                        width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
  theme_classic()+ theme(legend.position = "none")
ggsave(plot = p1, "/data/work/hecker/pica_nCount_RNA_ggplot2.pdf", width = 7, height = 4)

.export_plot <- DimPlot(pica_serica_brain_obj, group.by = "stage",cols = stage_colors,alpha = 0.4)
ggsave(plot = .export_plot, "/data/work/hecker/pica_stage.png",bg = "transparent", dpi=600, width =6, height = 6)

DimPlot(pica_serica_brain_obj, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="pica_serica_Tele_integrated_snn_res.0.9", alpha = 0.3)

DefaultAssay(pica_serica_brain_obj) <- "RNA"

FeaturePlot(pica_serica_brain_obj, features = "SLC17A6")

FeaturePlot(pica_serica_brain_obj, features = "GAD2")

FeaturePlot(pica_serica_brain_obj, features = "SPEF2")

FeaturePlot(pica_serica_brain_obj, features = "SOX2")

FeaturePlot(pica_serica_brain_obj, features = "PCP4")

FeaturePlot(pica_serica_brain_obj, features = "SOX2")

FeaturePlot(pica_serica_brain_obj, features = "SLC1A3")

DimPlot(pica_serica_brain_obj, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="new_celltype", alpha = 0.3)

.export_plot <- DimPlot(pica_serica_brain_obj, reduction = "umap", label = FALSE,group.by = "new_celltype",cols = cell_colors)
ggsave(plot = .export_plot, "/data/work/hecker/pica_celltype.png",bg = "transparent", dpi=600, width =7.5, height = 6)

region_colors <- c(
   'Diencephalon'= '#B0D5DF',
    'Cerebellum' ='#FFF463',
    'Midbrain' = '#A4E2C6',
    'Telencephalon' = '#D12920'
)

DimPlot(pica_serica_brain_obj, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="anno_level_1", alpha = 0.3)

pica_serica_brain_obj

.inputs_only <- "--integration-inputs" %in% commandArgs(trailingOnly = TRUE)
if (.inputs_only) {
  message("Exporting the original anno_level_1 subsets before label transfer.")
} else {
  select_source_ids <- function(x, ids) {
    meta <- x@meta.data
    by_species <- rownames(meta)[as.character(meta[["species"]]) %in% ids]
    by_individual <- rownames(meta)[as.character(meta[["individual"]]) %in% ids]
    if (length(by_species) && length(by_individual) && !setequal(by_species, by_individual)) {
      stop("Conflicting source IDs in species and individual. Verify object metadata.")
    }
    if (length(by_species)) return(subset(x, cells = by_species))
    if (!length(by_individual)) stop("Source IDs missing: ", paste(ids, collapse = ", "))
    message("Using exact source IDs in individual. The species column has been recoded.")
    subset(x, cells = by_individual)
  }

  aNSC <- readRDS('/data/work/hdWGCNA/aNSC_fourspecies.rds')

  NB <- readRDS('/data/work/hdWGCNA/NB_fourspecies.rds')

  NSC <- readRDS('/data/work/hdWGCNA/NSC_fourspecies.rds')

  IMN <- readRDS('/data/work/hdWGCNA/combined_ex_IMNs.rds')

  if ("species" %in% colnames(aNSC[[]])) table(aNSC$species)

  NB <- select_source_ids(NB, c("pica_adult", "pica_juvenile"))

  NSC <- select_source_ids(NSC, c("pica_adult", "pica_juvenile"))

  IMN <- select_source_ids(IMN, c("pica_adult", "pica_juvenile"))

  aNSC <- select_source_ids(aNSC, c("pica_adult", "pica_juvenile"))

  rownames(NB@meta.data)

  rownames(aNSC@meta.data)

  rownames(IMN@meta.data)

  rownames(NSC@meta.data)

  if (any(grepl("^pica_(adult|juvenile)_", c(colnames(NB), colnames(aNSC), colnames(IMN), colnames(NSC))))) {
    warning("Two-part prefixes detected. The original rule only removes the first part. Review the exact barcode intersection.")
  }
  rownames(NB@meta.data) <- sub("^[^_]*_", "", rownames(NB@meta.data))

  rownames(aNSC@meta.data) <- sub("^[^_]*_", "", rownames(aNSC@meta.data))

  rownames(IMN@meta.data) <- sub("^[^_]*_", "", rownames(IMN@meta.data))

  rownames(NSC@meta.data) <- sub("^[^_]*_", "", rownames(NSC@meta.data))

  head(pica_serica_brain_obj@meta.data)

  meta_NSC  <- NSC@meta.data[, "celltype_final", drop = FALSE]
  meta_aNSC <- aNSC@meta.data[, "celltype_final", drop = FALSE]
  meta_NB   <- NB@meta.data[, "celltype_final", drop = FALSE]
  meta_IMN   <- IMN@meta.data[, "celltype_final", drop = FALSE]
  if (anyDuplicated(c(rownames(meta_NSC), rownames(meta_aNSC), rownames(meta_NB), rownames(meta_IMN)))) {
    stop("Duplicate IDs across transferred states after prefix removal. Verify the original names.")
  }
  meta_combined <- rbind(meta_NSC, meta_aNSC, meta_NB,meta_IMN)

  pica_serica_brain_obj$celltype_final <- NA

  common_cells <- intersect(rownames(pica_serica_brain_obj@meta.data), rownames(meta_combined))

  if (!length(common_cells)) stop("No matching magpie IDs after prefix removal. Check whether the full individual prefix is present.")
  if (length(common_cells) < nrow(meta_combined)) {
    warning("Unmatched magpie IDs: ", nrow(meta_combined) - length(common_cells))
  }
  pica_serica_brain_obj@meta.data[common_cells, "celltype_final"] <- meta_combined[common_cells, "celltype_final"]

  pica_serica_brain_obj$celltype_new <- ifelse(
    is.na(pica_serica_brain_obj$celltype_final),
    as.character(pica_serica_brain_obj$new_celltype),
    as.character(pica_serica_brain_obj$celltype_final)
  )

  table(pica_serica_brain_obj$celltype_new)

  saveRDS(pica_serica_brain_obj, file = '/data/work/hecker/pica_reanno.rds')

  pica_serica <- readRDS('/data/work/hecker/pica_reanno.rds')

  meta <- pica_serica@meta.data %>%
    dplyr::select(sample, celltype_new)

  table(is.na(meta$sample))
  table(is.na(meta$celltype_new))

  cell_counts <- meta %>%
    group_by(sample, celltype_new) %>%
    summarise(n = n(), .groups = "drop")

  cell_counts_wide <- cell_counts %>%
    tidyr::pivot_wider(
      names_from = celltype_new,
      values_from = n,
      values_fill = 0
    )

  cell_counts_wide

  count_mat <- as.data.frame(cell_counts_wide)

  rownames(count_mat) <- count_mat$sample
  count_mat$sample <- NULL

  write.csv(
    count_mat,
    file = "/data/work/pica_serica/magpie_counts_by_library.csv",
    quote = FALSE
  )

}

regions_to_keep <- c("Astroependymal","Astrocyte")

pica_serica_ast_obj <- subset(pica_serica_brain_obj, subset = anno_level_1 %in% regions_to_keep)

table(pica_serica_ast_obj$anno_level_1)

regions_to_keep <- c("Excitatory")

pica_serica_ex_obj <- subset(pica_serica_brain_obj, subset = anno_level_1 %in% regions_to_keep)

table(pica_serica_ex_obj$anno_level_1)

regions_to_keep <- c("Oligo","OPC","OPC(NB)")

pica_serica_OL_obj <- subset(pica_serica_brain_obj, subset = anno_level_1 %in% regions_to_keep)

table(pica_serica_OL_obj$anno_level_1)

if (!.inputs_only) {
  inhibitory_labels <- c("Inh_CGE_like", "Inh_LGE_like", "Inh_MGE_like")
  stopifnot("new_celltype" %in% colnames(pica_serica_brain_obj@meta.data))
  inhibitory_cells <- rownames(pica_serica_brain_obj@meta.data)[
    as.character(pica_serica_brain_obj$new_celltype) %in% inhibitory_labels
  ]
  if (length(inhibitory_cells) == 0L) stop("No cells match the original inhibitory annotations.")
  pica_serica_inh_obj <- subset(pica_serica_brain_obj, cells = inhibitory_cells)
  saveRDS(pica_serica_inh_obj, file = "/data/output/pica_serica_inh_obj.rds")
}

saveRDS(pica_serica_ex_obj, file = "/data/output/pica_serica_ex_obj.rds")

saveRDS(pica_serica_ex_obj, file = "/data/work/pica_serica_ex_obj.rds")

saveRDS(pica_serica_OL_obj, file = "/data/work/pica_serica_OL_obj.rds")

saveRDS(pica_serica_ast_obj, file = "/data/output/pica_serica_ast_obj.rds")

if (!.inputs_only) {
  saveRDS(pica_serica_brain_obj, file = "/data/output/pica_serica_tele_obj.rds")

  if ("--inhibitory-comparison" %in% commandArgs(trailingOnly = TRUE)) {
    chick_brain_obj <- readRDS('/data/input/Files/ResultData/Notebook/NB2026031909464561109720/combined_inh.rds')

    pigeon_inh_obj <- readRDS('/data/input/Files/ResultData/Notebook/NB2026031916091177379184/pigeon_inh_obj.rds')

    zf_inh_obj <- readRDS('/data/input/Files/ResultData/Notebook/NB2026031916091177379184/zf_inh_obj.rds')

    pigeon_inh_obj

    zf_inh_obj

    chick_brain_obj

    pica_serica_inh_obj

    DefaultAssay(zf_inh_obj) <- "RNA"

    DefaultAssay(pigeon_inh_obj) <- "RNA"

    DefaultAssay(chick_brain_obj) <- "RNA"

    DefaultAssay(pica_serica_inh_obj) <- "RNA"

    obj_list <- list(
      pigeon_inh_obj = pigeon_inh_obj,
      chick_brain_obj = chick_brain_obj,
      pica_serica_inh_obj = pica_serica_inh_obj,
      zf_inh_obj = zf_inh_obj
    )

    common_genes <- Reduce(intersect, lapply(obj_list, rownames))

    obj_names <- names(obj_list)
    all_genes <- unique(unlist(lapply(obj_list, rownames)))

    gene_union <- Reduce(union, lapply(obj_list, rownames))

    genes_presence_df <- data.frame(gene_name = gene_union)

    for (i in 1:length(obj_list)) {
      obj_name <- obj_names[i]
      genes_presence_df[[obj_name]] <- gene_union %in% rownames(obj_list[[i]])
    }

    genes_presence_df$present_count <- rowSums(genes_presence_df[, 2:(length(obj_names)+1)])

    genes_presence_df$is_common_in_all <- genes_presence_df$present_count == length(obj_names)

    write.csv(genes_presence_df, file = "genes_presence_matrix.csv", row.names = FALSE)

    length(genes_presence_df$is_common_in_all)

    common_genes <- Reduce(intersect, lapply(obj_list, rownames))
    length(common_genes)
  }
}
