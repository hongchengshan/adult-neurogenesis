#!/usr/bin/env Rscript

for (output_dir in c("/data/work/plot", "/data/work/hdWGCNA")) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

library(Seurat)

library(tidyverse)
library(cowplot)
library(patchwork)

library(WGCNA)
library(hdWGCNA)

theme_set(theme_cowplot())

set.seed(12345)

enableWGCNAThreads(nThreads = 8)

seurat_obj <- readRDS('/data/work/hdWGCNA/combined_neurogenesis_three_species.rds')

DefaultAssay(seurat_obj) <- "RNA"

exc_IMN <- subset(
  seurat_obj,
  subset = celltype_final == "IMNs"
)

exc_IMN$wgcna_group <- "IMNs"

print(exc_IMN)

exc_IMN <- SetupForWGCNA(
  exc_IMN,
  gene_select = "fraction",
  fraction = 0.05,
  wgcna_name = "IMN_hdWGCNA"
)

exc_IMN$wgcna_group <- "IMNs"

exc_IMN <- MetacellsByGroups(
  seurat_obj = exc_IMN,
  group.by = c("wgcna_group",  "individual"),
  reduction = "pca",
  k = 25,
  max_shared = 10,
  ident.group = "wgcna_group"
)

exc_IMN <- NormalizeMetacells(exc_IMN)

m_obj <- GetMetacellObject(exc_IMN)

colnames(m_obj@meta.data)
table(m_obj$wgcna_group)

exc_IMN <- SetDatExpr(
  exc_IMN,
  group_name = "IMNs",
  group.by = "wgcna_group",
  assay = "RNA",
  slot = "data"
)

exc_IMN <- TestSoftPowers(
  exc_IMN,
  networkType = "signed"
)

plot_list <- PlotSoftPowers(exc_IMN)
print(wrap_plots(plot_list, ncol = 2))

soft_power <- 5

exc_IMN <- ConstructNetwork(
  exc_IMN,
  soft_power = soft_power,
  setDatExpr = FALSE,
  tom_name = "exc_IMN_TOM",
  overwrite_tom = TRUE
)

PlotDendrogram(exc_IMN, main='exc_IMN hdWGCNA Dendrogram')

exc_IMN <- ModuleEigengenes(
  exc_IMN,
  group.by.vars = NULL
)

exc_IMN <- ModuleConnectivity(
  exc_IMN,
  group.by = "wgcna_group",
  group_name = "IMNs"
)

exc_IMN <- ResetModuleNames(
  exc_IMN,
  new_name = "IMN-M"
)

modules <- GetModules(exc_IMN)
hub_genes_top20 <- GetHubGenes(exc_IMN, n_hubs = 20)

hub_genes_top50 <- GetHubGenes(exc_IMN, n_hubs = 50)

p <- PlotKMEs(exc_IMN, ncol=5)

print(p)

write.csv(
  modules,
  "exc_IMN_hdWGCNA_all_genes_modules.csv",
  row.names = FALSE
)

write.csv(
  hub_genes_top20,
  "exc_IMN_hdWGCNA_hub_genes_top20.csv",
  row.names = FALSE
)

saveRDS(
  exc_IMN,
  "/data/work/hdWGCNA/exc_IMN_hdWGCNA_seurat_obj.rds"
)

write.csv(
  hub_genes_top50,
  "exc_IMN_hdWGCNA_hub_genes_top50.csv",
  row.names = FALSE
)

seurat_obj <- readRDS('/data/work/hdWGCNA/exc_IMN_hdWGCNA_seurat_obj.rds')

seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors=15,
  min_dist=0.1
)

pdf(
  file =  "/data/work/plot/IMN-Module_Dendrogram_plot.pdf",
  width = 8,
  height = 4,
  useDingbats = FALSE
)
PlotDendrogram(seurat_obj, main='exc_IMN hdWGCNA Dendrogram')
dev.off()

ModuleNetworkPlot(
  seurat_obj,
  n_inner = 15,
  n_outer = 20,
  outdir = 'ModuleNetworks'
)

umap_df <- GetModuleUMAP(seurat_obj)

print(ggplot(umap_df, aes(x=UMAP1, y=UMAP2)) +
  geom_point(
   color=umap_df$color,
   size=umap_df$kME*2
  ) +
  umap_theme())

pdf(
  file =  "/data/work/plot/IMN-Module_umap_plot.pdf",
  width = 6,
  height = 6,
  useDingbats = FALSE
)

print(ModuleUMAPPlot(
  seurat_obj,
  edge.alpha=0.25,
  sample_edges=TRUE,
  edge_prop=0.1,
  label_hubs=2 ,
  keep_grey_edges=FALSE
))
dev.off()

print(DimPlot(seurat_obj, reduction = "umap", label = TRUE,group.by = "celltype_final"))

seurat_obj

library(UCell)

exc_IMN <- ModuleExprScore(
  exc_IMN,
  n_genes = 25,
  method='UCell'
)

exc_IMN@meta.data

print(ModuleRadarPlot(
  exc_IMN,
  group.by = 'sample_name',
  barcodes = exc_IMN@meta.data %>% subset(celltype == 'EXC_GLU-8') %>% rownames(),
  axis.label.size=4,
  grid.label.size=4
))

modules <- GetModules(exc_IMN)

table(modules$module)
