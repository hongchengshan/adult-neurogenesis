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

exc_NB <- subset(
  seurat_obj,
  subset = celltype_final == "NB"
)

exc_NB$wgcna_group <- "NB"

print(exc_NB)

exc_NB <- SetupForWGCNA(
  exc_NB,
  gene_select = "fraction",
  fraction = 0.05,
  wgcna_name = "NB_hdWGCNA"
)

exc_NB$wgcna_group <- "NB"

exc_NB <- MetacellsByGroups(
  seurat_obj = exc_NB,
  group.by = c("wgcna_group",  "individual"),
  reduction = "pca",
  k = 25,
  max_shared = 10,
  ident.group = "wgcna_group"
)

exc_NB <- NormalizeMetacells(exc_NB)

m_obj <- GetMetacellObject(exc_NB)

colnames(m_obj@meta.data)
table(m_obj$wgcna_group)

exc_NB <- SetDatExpr(
  exc_NB,
  group_name = "NB",
  group.by = "wgcna_group",
  assay = "RNA",
  slot = "data"
)

exc_NB <- TestSoftPowers(
  exc_NB,
  networkType = "signed"
)

plot_list <- PlotSoftPowers(exc_NB)
print(wrap_plots(plot_list, ncol = 2))

soft_power <- 3

exc_NB <- ConstructNetwork(
  exc_NB,
  soft_power = soft_power,
  setDatExpr = FALSE,
  tom_name = "exc_NB_TOM",
  overwrite_tom = TRUE
)

PlotDendrogram(exc_NB, main='exc_NB hdWGCNA Dendrogram')

exc_NB <- ModuleEigengenes(
  exc_NB,
  group.by.vars = NULL
)

exc_NB <- ModuleConnectivity(
  exc_NB,
  group.by = "wgcna_group",
  group_name = "NB"
)

exc_NB <- ResetModuleNames(
  exc_NB,
  new_name = "NB-M"
)

modules <- GetModules(exc_NB)
hub_genes_top20 <- GetHubGenes(exc_NB, n_hubs = 20)

hub_genes_top50 <- GetHubGenes(exc_NB, n_hubs = 50)

p <- PlotKMEs(exc_NB, ncol=5)

print(p)

write.csv(
  modules,
  "exc_NB_hdWGCNA_all_genes_modules.csv",
  row.names = FALSE
)

write.csv(
  hub_genes_top20,
  "exc_NB_hdWGCNA_hub_genes_top20.csv",
  row.names = FALSE
)

saveRDS(
  exc_NB,
  "/data/work/hdWGCNA/exc_NB_hdWGCNA_seurat_obj.rds"
)

write.csv(
  hub_genes_top50,
  "exc_NB_hdWGCNA_hub_genes_top50.csv",
  row.names = FALSE
)

seurat_obj <- readRDS('/data/work/hdWGCNA/exc_NB_hdWGCNA_seurat_obj.rds')

seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors=15,
  min_dist=0.1
)

pdf(
  file =  "/data/work/plot/NB-Module_Dendrogram_plot.pdf",
  width = 8,
  height = 4,
  useDingbats = FALSE
)
PlotDendrogram(seurat_obj, main='exc_NB hdWGCNA Dendrogram')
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
  file =  "/data/work/plot/NB-Module_umap_plot.pdf",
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

exc_NB <- ModuleExprScore(
  exc_NB,
  n_genes = 25,
  method='UCell'
)

exc_NB@meta.data

modules <- GetModules(exc_NB)

table(modules$module)
