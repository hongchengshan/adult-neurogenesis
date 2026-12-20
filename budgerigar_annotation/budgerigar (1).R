#!/usr/bin/env Rscript

library(Seurat)
library(Matrix)
library(dplyr)

matrix_paths <- c(
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/E10DA/2042-1-230308/filter_matrix",
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/E10DA/2042-2-230308/filter_matrix",

  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/P1DA/2039-1-230307/filter_matrix",
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/P1DA/2039-2-230307/filter_matrix",

  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/B01DA/4265-1-220613/filter_matrix",
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/B01DA/4265-2-220613/filter_matrix",
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/B01DA/4265-3-220613/filter_matrix",

  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/B10DA/2027-1-230310/filter_matrix",
  "/data/input/Files/data_transfer/shanhongcheng/matrix_BG_chicken/B10DA/2027-2-230310/filter_matrix"
)

matrix_paths <- unique(matrix_paths)

stage_map <- c(
  "B01DA" = "juvenile",
  "E10DA" = "E14",
  "P1DA"  = "P1",
  "B10DA" = "adult"
)

seurat_list <- lapply(matrix_paths, function(path) {

  stage_code <- sub(
    ".*matrix_BG_chicken/([^/]+)/.*",
    "\\1",
    path
  )

  sample_id <- sub(
    ".*/([^/]+)/filter_matrix$",
    "\\1",
    path
  )

  stage <- unname(stage_map[[stage_code]])

  message(
    "Reading: ", sample_id,
    " | stage = ", stage
  )

  counts <- Read10X(
    data.dir = path,
    gene.column = 1
  )

  obj <- CreateSeuratObject(
    counts = counts,
    project = "budgerigar_brain",
    min.cells = 3,
    min.features = 200
  )

  obj$stage <- stage
  obj$stage_code <- stage_code
  obj$sample_id <- sample_id

  return(obj)
})

names(seurat_list) <- sapply(
  matrix_paths,
  function(path) {
    sub(
      ".*/([^/]+)/filter_matrix$",
      "\\1",
      path
    )
  }
)

sapply(seurat_list, ncol)

sapply(
  seurat_list,
  function(x) unique(x$stage)
)

budgerigar_brain <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "budgerigar_brain"
)

budgerigar_brain

table(budgerigar_brain$stage)

table(
  budgerigar_brain$stage,
  budgerigar_brain$sample_id
)

for (directory in c("/data/work/hecker/budgerigar", "/data/work/plot")) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

library("tidyverse")
library("cowplot")
library("patchwork")
library("ggplot2")

budgerigar_brain$log10GenesPerUMI <- log10(budgerigar_brain$nFeature_RNA) / log10(budgerigar_brain$nCount_RNA)

budgerigar_brain <- subset(budgerigar_brain, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
                                 nCount_RNA > 500 & nCount_RNA < 10000 & log10GenesPerUMI > 0.8)

budgerigar_brain

budgerigar_brain_list <- SplitObject(budgerigar_brain, split.by = "sample_id")

for (name in names(budgerigar_brain_list)) {

    budgerigar_brain_list[[name]] <- NormalizeData(budgerigar_brain_list[[name]], normalization.method = "LogNormalize", assay = "RNA")

    budgerigar_brain_list[[name]] <- FindVariableFeatures(budgerigar_brain_list[[name]], assay = "RNA", nfeatures = 3000, selection.method = "vst")
}

integrated_features <- SelectIntegrationFeatures(object.list = budgerigar_brain_list)

budgerigar_brain_list <- lapply(X = budgerigar_brain_list, FUN = function(x) {
    x <- ScaleData(x, features = integrated_features, verbose = FALSE)
    x <- RunPCA(x, features = integrated_features, verbose = FALSE)
})

anchors <- FindIntegrationAnchors(object.list = budgerigar_brain_list, anchor.features = integrated_features, reduction = "rpca")

budgerigar_brain <- IntegrateData(anchorset = anchors, normalization.method = "LogNormalize")

variable_feature <- rownames(budgerigar_brain)

budgerigar_brain <- ScaleData(budgerigar_brain, features = variable_feature, vars.to.regress = c("nCount_RNA"))

options(repr.plot.width = 9, repr.plot.height = 9)
DefaultAssay(budgerigar_brain) <- "integrated"

budgerigar_brain <- RunPCA(budgerigar_brain, assay = "integrated", verbose = T)

budgerigar_brain <- FindNeighbors(budgerigar_brain, dims = 1:40, reduction = "pca")

library(Seurat)
library(dplyr)

budgerigar_brain <- RunUMAP(budgerigar_brain, dims = 1:40, verbose = TRUE)

cluster_results <- list()

for (i in c(0.3,0.6,0.9,1,1.2,1.5, 1.8, 2)) {
  budgerigar_brain <- FindClusters(budgerigar_brain, resolution = i)

  res_col_name <- paste0("integrated_snn_res.", i)
  new_col_name <- paste0("budgie_Tele_", res_col_name)
  colnames(budgerigar_brain@meta.data)[colnames(budgerigar_brain@meta.data) == res_col_name] <- new_col_name

  cluster_results[[paste0("resolution_", i)]] <- budgerigar_brain

  plot <- DimPlot(budgerigar_brain, reduction = "umap", label = TRUE) +
    labs(title = paste0("Resolution: ", i))
  print(plot)
}

saveRDS(budgerigar_brain, file = '/data/work/hecker/budgerigar/budgerigar_brain_unannotated.rds')

DefaultAssay(budgerigar_brain) <- "RNA"

hecker_reanno <- readRDS('/data/work/hecker/hecker_reanno.rds')

hecker_reanno <- subset(hecker_reanno, subset = celltype_new != "Others")

table(hecker_reanno$celltype_new)

budgerigar_brain$dataset <- "budgie"
hecker_reanno$dataset  <- "chicken"
common_genes <- intersect(rownames(hecker_reanno), rownames(budgerigar_brain))
length(common_genes)

hecker_reanno_sub <- subset(hecker_reanno, features = common_genes)
budgerigar_brain_sub  <- subset(budgerigar_brain,  features = common_genes)
merge_NSC <- merge(
  x = budgerigar_brain_sub,
  y = hecker_reanno_sub,
  add.cell.ids = c("budgie", "chicken"),
  project = "merge_NSC"
)

table(merge_NSC$dataset)

table(merge_NSC$orig.ident, merge_NSC$dataset)

budgerigar_brain_sub <- NormalizeData(
  budgerigar_brain_sub,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

budgerigar_brain_sub <- FindVariableFeatures(
  budgerigar_brain_sub,
  selection.method = "vst",
  nfeatures = 3000
)

budgerigar_brain_sub <- ScaleData(
  budgerigar_brain_sub,
  features = VariableFeatures(budgerigar_brain_sub)
)

budgerigar_brain_sub <- RunPCA(
  budgerigar_brain_sub,
  features = VariableFeatures(budgerigar_brain_sub),
  npcs = 50,
  verbose = FALSE
)

hecker_reanno_sub <- NormalizeData(
  hecker_reanno_sub,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

hecker_reanno_sub <- FindVariableFeatures(
  hecker_reanno_sub,
  selection.method = "vst",
  nfeatures = 3000
)

hecker_reanno_sub <- ScaleData(
  hecker_reanno_sub,
  features = VariableFeatures(hecker_reanno_sub)
)

hecker_reanno_sub <- RunPCA(
  hecker_reanno_sub,
  features = VariableFeatures(hecker_reanno_sub),
  npcs = 50,
  verbose = FALSE
)

library(Seurat)
library(dplyr)
library(pheatmap)

anchors <- FindTransferAnchors(
  reference = hecker_reanno_sub,
  query = budgerigar_brain_sub,
  normalization.method = "LogNormalize",
  reference.reduction = "pca",

  dims = 1:30
)
predictions <- TransferData(
  anchorset = anchors,
  refdata = hecker_reanno_sub$celltype_new,
  dims = 1:30
)

budgerigar_brain <- AddMetaData(
  budgerigar_brain,
  metadata = predictions
)

colnames(budgerigar_brain@meta.data)

budgerigar_brain$neurogenic_state <- ifelse(
  budgerigar_brain$budgie_Tele_integrated_snn_res.1.2 == "29", "NSC",
  ifelse(budgerigar_brain$budgie_Tele_integrated_snn_res.1.2 == "0", "IMNs", "others")
)

budgerigar_brain$neurogenic_state <- factor(
  budgerigar_brain$neurogenic_state,
  levels = c("NSC", "IMNs", "others")
)

options(repr.plot.width = 8, repr.plot.height =6)

table(budgerigar_brain$neurogenic_state)

cell_colors_prediction <- c(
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
'NB' = '#B5D9CD',
'Others' = '#C6E25C'
)

cell_colors_neurogenic <- c(
  'aNSC'   = '#F0635C',
  'NSC'    = '#F0635C',
  'IMNs'   = '#F0C889',
  'others' = '#BEBEBE'
)

.export_plot <- DimPlot(budgerigar_brain, label = FALSE, reduction = "umap",
        raster=FALSE,group.by ="predicted.id",cols = cell_colors_prediction
             )
ggsave(plot = .export_plot, "/data/work/budgerigar_brain_predicted.id.pdf",bg = "transparent", dpi=600, width =8, height = 6)

.export_plot <- DimPlot(budgerigar_brain, label = FALSE, reduction = "umap",
        raster=FALSE,group.by ="neurogenic_state",cols = cell_colors_neurogenic
             )

ggsave(plot = .export_plot, "/data/work/budgerigar_brain_neurogenic_state.pdf",bg = "transparent", dpi=600, width =7, height = 6)

library(dplyr)
library(pheatmap)

meta <- budgerigar_brain@meta.data
print(head(meta))

score_cols <- grep("^prediction\\.score", colnames(meta), value = TRUE)

if (length(score_cols) == 0) {
  stop("No prediction.score columns found in metadata; confirm that TransferData results have been added to meta.data.")
}

score_mat <- as.matrix(meta[, score_cols, drop = FALSE])

rownames(score_mat) <- colnames(budgerigar_brain)

colnames(score_mat) <- gsub("^prediction\\.score\\.?", "", colnames(score_mat))
colnames(score_mat) <- gsub("_", "-", colnames(score_mat))

df_scores <- as.data.frame(score_mat)
df_scores$query_celltype <- budgerigar_brain$budgie_Tele_integrated_snn_res.1.2

heatmap_data <- df_scores %>%
  group_by(query_celltype) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  as.data.frame()

rownames(heatmap_data) <- heatmap_data$query_celltype
heatmap_mat <- as.matrix(heatmap_data[, -1])

heatmap_mat_t <- t(heatmap_mat)

heatmap_mat_t[!is.finite(heatmap_mat_t)] <- 0

pheatmap(heatmap_mat_t,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         color = colorRampPalette(c("white", "orange", "firebrick3"))(100),
         main = "Method 2: Label Transfer Prediction Scores",
         fontsize = 10,
         border_color = NA,
         width = 6, height = 8,
         filename = "heatmap_budgie_predictions_w6.pdf")

pheatmap(heatmap_mat_t,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         color = colorRampPalette(c("white", "orange", "firebrick3"))(100),
         main = "Method 2: Label Transfer Prediction Scores",
         fontsize = 10,
         border_color = NA,
         width =7.5, height = 8,
         filename = "heatmap_budgie_predictions.pdf")

saveRDS(budgerigar_brain, file = '/data/work/hecker/budgerigar/budgerigar_brain_annotated_label_transfer.rds')

budgerigar_brain <- readRDS('/data/work/hecker/budgerigar/budgerigar_brain_annotated_label_transfer.rds')

budgerigar_brain

.export_plot <- DimPlot(budgerigar_brain, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="stage", alpha = 0.9)
ggsave(plot = .export_plot, "/data/work/budgerigar_brain_stage.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- DimPlot(budgerigar_brain, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="budgie_Tele_integrated_snn_res.1.2", alpha = 0.9)
ggsave(plot = .export_plot, "/data/work/budgerigar_brain_res.1.2.pdf",bg = "transparent", dpi=600, width =8, height = 6)

DefaultAssay(budgerigar_brain) <- "RNA"

.export_plot <- FeaturePlot(budgerigar_brain, features = "TOP2A")
ggsave(plot = .export_plot, "/data/work/budgerigar_TOP2A.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(budgerigar_brain, features = "SLC1A3")
ggsave(plot = .export_plot, "/data/work/budgerigar_SLC1A3.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(budgerigar_brain, features = "SOX4")
ggsave(plot = .export_plot, "/data/work/budgerigar_SOX4.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(budgerigar_brain, features = "MEIS2")
ggsave(plot = .export_plot, "/data/work/budgerigar_MEIS2_first.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(budgerigar_brain, features = "SOX11")
ggsave(plot = .export_plot, "/data/work/budgerigar_SOX11.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- FeaturePlot(budgerigar_brain, features = "MEIS2")
ggsave(plot = .export_plot, "/data/work/budgerigar_MEIS2.pdf",bg = "transparent", dpi=600, width =6.5, height = 6)

.export_plot <- VlnPlot(budgerigar_brain, features = c("SOX4","SOX11","MEIS2","SLC1A3","TOP2A"),group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0,
        ncol = 1)
ggsave(plot = .export_plot, "/data/work/budgerigar_vlnplot.pdf",bg = "transparent", dpi=600, width =20, height = 10)

VlnPlot(budgerigar_brain, features = "MEIS2",group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0)

VlnPlot(budgerigar_brain, features = "SOX11",group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0)

VlnPlot(budgerigar_brain, features = "SLC1A3",group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0)

VlnPlot(budgerigar_brain, features = "AQP4",group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0)

VlnPlot(budgerigar_brain, features = "TOP2A",group.by ="budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0)

FeaturePlot(budgerigar_brain, features = "MEIS2")

FeaturePlot(budgerigar_brain, features = "MEIS2")

FeaturePlot(budgerigar_brain, features = "SOX11")

FeaturePlot(budgerigar_brain, features = "DCX")

DimPlot(budgerigar_brain, label = TRUE, reduction = "umap",
        raster=FALSE,group.by ="budgie_Tele_integrated_snn_res.1.2", alpha = 0.3)

budgerigar_brain

library(Seurat)
library(ggplot2)
library(ggridges)
library(dplyr)
library(rstatix)

budgerigar_brain <- readRDS('/data/work/hecker/budgerigar/budgerigar_brain_unannotated.rds')

options(repr.plot.width = 20, repr.plot.height = 10)

NSC_module <- unique(c(
  "SLC22A16", "WNT7A", "SLC15A2", "SLC39A12", "VIT", "PLCD1",
  "TGFBR2", "FAM107A", "NR2E1", "LRIG1", "RREB1", "EGF", "GJA1",
  "PREX2", "PLPP3", "SOX9", "TNS1", "VAV3", "FGFR3", "SLC25A22",
  "RFTN2", "ITGA2", "MLC1", "ETNPPL", "SLC25A42", "FKBP5",
  "ITGB5", "GPLD1", "ACOT12", "CSPG5", "FGFR2", "FAM167A",
  "SOX21", "PDZRN3", "SMOX", "NT5E", "DOCK1", "PSAT1", "SNX8",
  "AP1S2", "ANKRD9", "EMX2", "MOGAT1", "NEK6", "ADGRG1",
  "KLF15", "APPL2", "FLOT2", "HADH", "ZBTB46", "NR1H3"
))

IMN_module <- unique(c(
  "PTPN5", "SYT7", "ZEB2", "MAPRE2", "PDE4D", "SOX4", "ZNF804A",
  "TMEFF2", "TBC1D9", "EPHB1", "KIF5C", "SLF1", "SMARCE1",
  "DUSP8", "CTIF", "CELF6", "TTC28", "RNF165", "GNG2", "FIGN",
  "DCX", "EDIL3", "CLASP1", "DCLK2", "TUBB3",

  "GRIN2B", "MAP2", "LINGO1", "HNRNPAB", "AFF2", "KCNT1",
  "BASP1", "AFAP1", "ST8SIA2", "PLXNA2", "EFNB1", "MN1",
  "KCNQ2", "ST8SIA4", "RSPO3", "TBR1", "SSBP3", "KCNC1",
  "BCL11B", "SYN3", "CCSER1", "CELF4", "ANKRD10"
))

aNSC_module <- unique(c(
  "SLC15A2", "SOX21", "NR2E1", "CHD7", "CRB2", "PDE3A",
  "RFX4", "FAM53A", "PODXL", "AQP4", "MYO10", "SH3RF1",
  "MSI1", "TCF7L2", "CCND1", "SALL3",

  "GLI3", "BOC", "FGFRL1", "CELSR1", "MID1", "SEMA5B",
  "FAT4", "SALL1", "PLEKHG1", "MEGF10", "PRKD1", "PRKCD",
  "TNFRSF19"
))

NB_module <- unique(c(
  "TCF7L2", "MEGF10", "CDH19", "DLC1", "DAAM2", "PTPN3",
  "PPP1R16B", "RNF220", "ERBB4", "IL1RAPL2", "MTUS1", "CREB5",
  "PHYHIPL", "GAB1", "ELMO1", "ZNF536", "LRRTM3", "GRM7",
  "PKP4", "THSD7A", "MAP7", "ENPP2", "OTUD7A", "LRRC4C",
  "ARHGEF3", "RRBP1", "CDH20", "PTPRE", "CA8", "LIMCH1",

  "DOCK1", "FGFR2", "MID1", "SEMA5B", "SMURF1", "PALM2AKAP2",
  "SGK1", "KANK1", "RILPL1", "FAM102A", "RCAN2", "ZDHHC20",
  "TTLL7", "LGR5", "PLXDC2", "XKR6", "LPAR1", "ZNF385B",
  "THSD7B", "SLC12A2", "TIMP4", "MTMR2", "SVIL", "PDE7B",
  "CYTH3", "RAPGEF6", "PRPSAP1", "HIPK2", "SPECC1", "SLK",
  "PTPDC1", "ZDHHC8"
))

library(Seurat)
library(ggplot2)
library(patchwork)

modules <- list(
  NSC  = NSC_module,
  aNSC = aNSC_module,
  NB   = NB_module,
  IMN  = IMN_module
)

module_genes_present <- lapply(modules, function(x) {
  intersect(x, rownames(budgerigar_brain))
})

sapply(module_genes_present, length)

for (module_name in names(module_genes_present)) {

  genes_use <- module_genes_present[[module_name]]

  budgerigar_brain <- AddModuleScore(
    object = budgerigar_brain,
    features = list(genes_use),
    name = paste0(module_name, "_Score"),
    assay = "RNA"
  )
}

p_NSC <- VlnPlot(
  budgerigar_brain,
  features = "NSC_Score1",
  group.by = "budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0
) +
  ggtitle("NSC module") +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

p_aNSC <- VlnPlot(
  budgerigar_brain,
  features = "aNSC_Score1",
  group.by = "budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0
) +
  ggtitle("aNSC module") +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

p_NB <- VlnPlot(
  budgerigar_brain,
  features = "NB_Score1",
  group.by = "budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0
) +
  ggtitle("NB module") +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

p_IMN <- VlnPlot(
  budgerigar_brain,
  features = "IMN_Score1",
  group.by = "budgie_Tele_integrated_snn_res.1.2",
  pt.size = 0
) +
  ggtitle("IMN module") +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

p_NSC

p_IMN

p_aNSC

budgerigar_brain$NSC_annotation <- ifelse(
  budgerigar_brain$budgie_Tele_integrated_snn_res.1.2 == "29",
  "NSC",
  "others"
)

budgerigar_brain$NSC_annotation <- factor(
  budgerigar_brain$NSC_annotation,
  levels = c("NSC", "others")
)

budgerigar_brain$IMN_annotation <- ifelse(
  budgerigar_brain$budgie_Tele_integrated_snn_res.1.2 == "0",
  "IMNs",
  "others"
)

budgerigar_brain$IMN_annotation <- factor(
  budgerigar_brain$IMN_annotation,
  levels = c("IMNs", "others")
)

p1 <- ggplot()

vln_data_IMN <- FetchData(budgerigar_brain, vars = c("IMN_annotation", "IMN_Score1"))

p1 <- ggplot()

vln_data_NSC <- FetchData(budgerigar_brain, vars = c("NSC_annotation", "NSC_Score1"))

p1 <- ggplot()

vln_data_aNSC <- FetchData(budgerigar_brain, vars = c("NSC_annotation", "aNSC_Score1"))

vln_data_IMN$group <- ifelse(vln_data_IMN$IMN_annotation == "IMNs", "IMNs", "others")

vln_data_NSC$group <- ifelse(vln_data_NSC$NSC_annotation == "NSC", "NSC", "others")

vln_data_aNSC$group <- ifelse(vln_data_aNSC$NSC_annotation == "NSC", "NSC", "others")

t_test_result <- wilcox.test(IMN_Score1 ~ group, data = vln_data_IMN)
print(t_test_result)

t_test_result <- wilcox.test(NSC_Score1 ~ group, data = vln_data_NSC)
print(t_test_result)

t_test_result <- wilcox.test(aNSC_Score1 ~ group, data = vln_data_aNSC)
print(t_test_result)

library(ggplot2)
library(ggpubr)

p1 <- ggplot(vln_data_aNSC, aes(x = group, y = aNSC_Score1, fill = group)) +
  geom_violin(width = 1) +
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  scale_fill_manual(values = c("NSC" = "#F0635C", "others" = "lightgray")) +
  labs(x = "Group", y = "aNSC_Score1") +
  theme_classic() +
  theme(legend.position = "none")

p1 <- p1 + stat_compare_means(
  method = "wilcox.test",
  comparisons = list(c("NSC", "others")),
  label = "p.signif",
  label.y = max(vln_data_aNSC$aNSC_Score1) * 1.1
)
ggsave(plot = p1, "/data/work/plot/vln_data_aNSC_annotation.pdf", width = 6, height = 6)

library(ggplot2)
library(dplyr)
library(patchwork)

nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467),
  group = "NSC"
)

cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969),
  group = "Cluster0"
)

df_all <- bind_rows(nsc, cluster0)

stage_order <- c("E14", "P1", "juvenile", "adult")
df_all$stage <- factor(df_all$stage, levels = stage_order)

my_colors <- c("#FFE4E1", "#FFEBDA", "#FFF3D4", "#FFFACD")
names(my_colors) <- stage_order

df_all <- df_all %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100,
         label = paste0(round(percent, 1), "%")) %>%
  ungroup()

make_pie <- function(data, group_name) {
  data_sub <- filter(data, group == group_name)
  ggplot(data_sub, aes(x = "", y = percent, fill = stage)) +
    geom_bar(stat = "identity", width = 1) +
    coord_polar(theta = "y") +
    geom_text(aes(label = label),
              position = position_stack(vjust = 0.5),
              size = 5, fontface = "bold") +
    scale_fill_manual(values = my_colors, drop = FALSE) +
    labs(title = paste(group_name, "stage distribution")) +
    theme_void() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
}

p1 <- make_pie(df_all, "NSC")
p2 <- make_pie(df_all, "Cluster0")

combined <- p1 + p2 + plot_annotation(title = "Cell proportion across stages")

ggsave("/data/work/plot/pie_stage_charts.pdf", plot = combined, width = 10, height = 6)

df_nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467)
)

df_cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969)
)
df_nsc$stage <- factor(df_nsc$stage, levels = c("E14", "P1", "juvenile", "adult"))
df_cluster0$stage <- factor(df_cluster0$stage, levels = c("E14", "P1", "juvenile", "adult"))

par(mfrow = c(1, 2))
pie(df_nsc$count, labels = df_nsc$stage, main = "NSC stage distribution")
pie(df_cluster0$count, labels = df_cluster0$stage, main = "Cluster 0 stage distribution")
par(mfrow = c(1, 1))

library(ggplot2)

add_pct <- function(df) {
  df$fraction <- df$count / sum(df$count)
  df$percent <- paste0(round(df$fraction * 100, 1), "%")
  df$label <- paste0(df$stage, "\n", df$percent)
  return(df)
}

df_nsc <- add_pct(df_nsc)
df_cluster0 <- add_pct(df_cluster0)

p1 <- ggplot(df_nsc, aes(x = "", y = count, fill = stage)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5)) +
  labs(title = "NSC stage distribution") +
  theme_void() +
  theme(legend.position = "bottom")

p2 <- ggplot(df_cluster0, aes(x = "", y = count, fill = stage)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5)) +
  labs(title = "Cluster 0 stage distribution") +
  theme_void() +
  theme(legend.position = "bottom")

library(patchwork)
p1 + p2

library(ggplot2)
library(dplyr)

nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467),
  group = "NSC"
)

cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969),
  group = "Cluster0"
)

df <- rbind(nsc, cluster0)

df$stage <- factor(df$stage, levels = c("E14", "P1", "juvenile", "adult"))

df <- df %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100) %>%
  ungroup()

p_percent <- ggplot(df, aes(x = stage, y = percent, color = group, group = group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Cell proportion across developmental stages",
       x = "Stage", y = "Percentage (%)") +
  theme_minimal() +
  theme(legend.title = element_blank())

print(p_percent)

library(ggplot2)
library(grid)
library(dplyr)

nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467),
  group = "NSC"
)
cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969),
  group = "Cluster0"
)
df <- rbind(nsc, cluster0)
df$stage <- factor(df$stage, levels = c("E14", "P1", "juvenile", "adult"))

df <- df %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100) %>%
  ungroup()

gradient_colors <- colorRampPalette(c("#FFE4E1", "#FFB6C1", "#FF69B4"))(100)
gradient <- rasterGrob(gradient_colors,
                       width = unit(1, "npc"),
                       height = unit(1, "npc"),
                       interpolate = TRUE)

p <- ggplot(df, aes(x = stage, y = percent, color = group, group = group)) +
  annotation_custom(gradient, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  geom_line(size = 1.5) +
  geom_point(size = 4, shape = 21, fill = "white", stroke = 1.5) +
  labs(title = "Cell proportion across developmental stages",
       x = "Developmental stage", y = "Percentage (%)") +
  scale_color_manual(values = c("NSC" = "#2E4057", "Cluster0" = "#D81B60")) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_line(color = "white", linetype = "dashed"),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

print(p)

library(ggplot2)
library(grid)
library(dplyr)

nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467),
  group = "NSC"
)
cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969),
  group = "Cluster0"
)
df <- rbind(nsc, cluster0)
df$stage <- factor(df$stage, levels = c("E14", "P1", "juvenile", "adult"))

df <- df %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100) %>%
  ungroup()

gradient_colors <- colorRampPalette(c("#FFE4E1", "#FFFACD"))(100)
gradient <- rasterGrob(gradient_colors,
                       width = unit(1, "npc"),
                       height = unit(1, "npc"),
                       interpolate = TRUE)

p <- ggplot(df, aes(x = stage, y = percent, color = group, group = group)) +
  annotation_custom(gradient, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  geom_line(size = 1.5) +
  geom_point(size = 4, shape = 21, fill = "white", stroke = 1.5) +
  labs(title = "Cell proportion across developmental stages",
       x = "Developmental stage", y = "Percentage (%)") +
  scale_color_manual(values = c("NSC" = "#2E4057", "Cluster0" = "#D81B60")) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_line(color = "white", linetype = "dashed"),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

print(p)

library(ggplot2)
library(grid)
library(dplyr)

nsc <- data.frame(
  stage = c("adult", "E14", "P1"),
  count = c(105, 283, 467),
  group = "NSC"
)
cluster0 <- data.frame(
  stage = c("adult", "E14", "juvenile", "P1"),
  count = c(791, 1083, 897, 1969),
  group = "Cluster0"
)
df <- rbind(nsc, cluster0)
df$stage <- factor(df$stage, levels = c("E14", "P1", "juvenile", "adult"))

df <- df %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100) %>%
  ungroup()

gradient_colors <- colorRampPalette(c("#FFE4E1", "#FFFACD"))(100)
gradient_matrix <- matrix(gradient_colors, nrow = 1)
gradient <- rasterGrob(gradient_matrix,
                       width = unit(1, "npc"),
                       height = unit(1, "npc"),
                       interpolate = TRUE)

p <- ggplot(df, aes(x = stage, y = percent, color = group, group = group)) +
  annotation_custom(gradient, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  geom_line(size = 1.8) +
  geom_point(size = 5, shape = 21, fill = "white", stroke = 1.8) +
  labs(title = "Cell proportion across developmental stages",
       x = "Developmental stage", y = "Percentage (%)") +
  scale_color_manual(values = c("NSC" = "black", "Cluster0" = "#F0C889")) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_line(color = "white", linetype = "dashed", size = 0.5),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

print(p)
ggsave(plot = p, "/data/work/plot/neurogenesis proportion across developmental stages.pdf", width = 7.5, height = 4.5)

library(ggplot2)
library(ggpubr)

p1 <- ggplot(vln_data_NSC, aes(x = group, y = NSC_Score1, fill = group)) +
  geom_violin(width = 1) +
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  scale_fill_manual(values = c("NSC" = "#E7F4E2", "others" = "lightgray")) +
  labs(x = "Group", y = "NSC_Score1") +
  theme_classic() +
  theme(legend.position = "none")

p1 <- p1 + stat_compare_means(
  method = "wilcox.test",
  comparisons = list(c("NSC", "others")),
  label = "p.signif",
  label.y = max(vln_data_NSC$NSC_Score1) * 1.1
)
ggsave(plot = p1, "/data/work/plot/vln_data_NSC_annotation_first.pdf", width = 6, height = 6)

library(ggplot2)
library(ggpubr)

p1 <- ggplot(vln_data_NSC, aes(x = group, y = NSC_Score1, fill = group)) +
  geom_violin(width = 1) +
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  scale_fill_manual(values = c("NSC" = "#E7F4E2", "others" = "lightgray")) +
  labs(x = "Group", y = "NSC_Score1") +
  theme_classic() +
  theme(legend.position = "none")

p1 <- p1 + stat_compare_means(
  method = "wilcox.test",
  comparisons = list(c("NSC", "others")),
  label = "p.signif",
  label.y = max(vln_data_NSC$NSC_Score1) * 1.1
)
ggsave(plot = p1, "/data/work/plot/vln_data_NSC_annotation.pdf", width = 6, height = 6)

library(ggplot2)
library(ggpubr)

p1 <- ggplot(vln_data_IMN, aes(x = group, y = IMN_Score1, fill = group)) +
  geom_violin(width = 1) +
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  scale_fill_manual(values = c("IMNs" = "#F0C889", "others" = "lightgray")) +
  labs(x = "Group", y = "IMN_Score1") +
  theme_classic() +
  theme(legend.position = "none")

p1 <- p1 + stat_compare_means(
  method = "wilcox.test",
  comparisons = list(c("IMNs", "others")),
  label = "p.signif",
  label.y = max(vln_data_IMN$IMN_Score1) * 1.1
)
ggsave(plot = p1, "/data/work/plot/vln_data_IMN_annotation.pdf", width = 6, height = 6)

table(
  budgerigar_brain$stage[
    budgerigar_brain$NSC_annotation == "NSC"
  ]
)

table(
  budgerigar_brain$stage[
    budgerigar_brain$budgie_Tele_integrated_snn_res.1.2 == "0"
  ]
)

budgerigar_brain

p <- VlnPlot(
  budgerigar_brain,
  features = c("IMN_Score1"),
  group.by = "IMN_annotation",
  pt.size = 0,
  ncol = 1
) &
  theme_classic() &
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5)
  )

p

p <- VlnPlot(
  budgerigar_brain,
  features = c("NSC_Score1", "aNSC_Score1"),
  group.by = "NSC_annotation",
  pt.size = 0,
  ncol = 2
) &
  theme_classic() &
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5)
  )

p

p_NB

bassi <- readRDS('/data/work/hecker/bassi_reanno.rds')

table(bassi$celltype_new)

bassi

common_genes <- intersect(rownames(budgerigar_brain), rownames(bassi))
length(common_genes)
budgerigar_brain <- budgerigar_brain[rownames(budgerigar_brain) %in% common_genes,]
bassi <- bassi[rownames(bassi) %in% common_genes,]
DefaultAssay(budgerigar_brain) <- "RNA"
features <- rownames(budgerigar_brain)
anchors <- FindTransferAnchors(reference = bassi, query = budgerigar_brain,features = features)
predictions <- TransferData(anchorset = anchors, refdata = bassi$celltype_new)
budgerigar_brain <- AddMetaData(object = budgerigar_brain, metadata = predictions)
saveRDS(budgerigar_brain, file = '/data/work/hecker/budgerigar/budgerigar_brain_stage.rds')
write.csv(predictions,"/data/work/hecker/budgerigar/metadata_stage.csv")

table(budgerigar_brain$predicted.id)
