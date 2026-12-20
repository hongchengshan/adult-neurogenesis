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

exc_aNSC <- subset(
  seurat_obj,
  subset = celltype_final == "aNSC"
)

exc_aNSC$wgcna_group <- "aNSC"

print(exc_aNSC)

exc_aNSC <- SetupForWGCNA(
  exc_aNSC,
  gene_select = "fraction",
  fraction = 0.05,
  wgcna_name = "aNSC_hdWGCNA"
)

exc_aNSC$wgcna_group <- "aNSC"

exc_aNSC <- MetacellsByGroups(
  seurat_obj = exc_aNSC,
  group.by = c("wgcna_group",  "individual"),
  reduction = "pca",
  k = 25,
  max_shared = 10,
  ident.group = "wgcna_group"
)

exc_aNSC <- NormalizeMetacells(exc_aNSC)

m_obj <- GetMetacellObject(exc_aNSC)

colnames(m_obj@meta.data)
table(m_obj$wgcna_group)

exc_aNSC <- SetDatExpr(
  exc_aNSC,
  group_name = "aNSC",
  group.by = "wgcna_group",
  assay = "RNA",
  slot = "data"
)

exc_aNSC <- TestSoftPowers(
  exc_aNSC,
  networkType = "signed"
)

plot_list <- PlotSoftPowers(exc_aNSC)
print(wrap_plots(plot_list, ncol = 2))

soft_power <- 7

exc_aNSC <- ConstructNetwork(
  exc_aNSC,
  soft_power = soft_power,
  setDatExpr = FALSE,
  tom_name = "exc_aNSC_TOM",
  overwrite_tom = TRUE
)

PlotDendrogram(exc_aNSC, main='exc_aNSC hdWGCNA Dendrogram')

exc_aNSC <- ModuleEigengenes(
  exc_aNSC,
  group.by.vars = NULL
)

exc_aNSC <- ModuleConnectivity(
  exc_aNSC,
  group.by = "wgcna_group",
  group_name = "aNSC"
)

exc_aNSC <- ResetModuleNames(
  exc_aNSC,
  new_name = "aNSC-M"
)

modules <- GetModules(exc_aNSC)
hub_genes_top20 <- GetHubGenes(exc_aNSC, n_hubs = 20)

hub_genes_top50 <- GetHubGenes(exc_aNSC, n_hubs = 50)

write.csv(
  modules,
  "exc_aNSC_hdWGCNA_all_genes_modules.csv",
  row.names = FALSE
)

write.csv(
  hub_genes_top20,
  "exc_aNSC_hdWGCNA_hub_genes_top20.csv",
  row.names = FALSE
)

saveRDS(
  exc_aNSC,
  "/data/work/hdWGCNA/exc_aNSC_hdWGCNA_seurat_obj.rds"
)

write.csv(
  hub_genes_top50,
  "exc_aNSC_hdWGCNA_hub_genes_top50.csv",
  row.names = FALSE
)

seurat_obj <- readRDS('/data/work/hdWGCNA/exc_aNSC_hdWGCNA_seurat_obj.rds')

pdf(
  file =  "/data/work/plot/aNSC-Module_Dendrogram_plot.pdf",
  width = 8,
  height = 4,
  useDingbats = FALSE
)
PlotDendrogram(seurat_obj, main='exc_aNSC hdWGCNA Dendrogram')
dev.off()

ModuleNetworkPlot(
  seurat_obj,
  n_inner = 15,
  n_outer = 20,
  outdir = 'ModuleNetworks'
)

seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 10,
  n_neighbors=15,
  min_dist=0.1
)

umap_df <- GetModuleUMAP(seurat_obj)

print(ggplot(umap_df, aes(x=UMAP1, y=UMAP2)) +
  geom_point(
   color=umap_df$color,
   size=umap_df$kME*2
  ) +
  umap_theme())

pdf(
  file =  "/data/work/plot/aNSC-Module_umap_plot.pdf",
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

exc_aNSC <- ModuleExprScore(
  exc_aNSC,
  n_genes = 25,
  method='UCell'
)

exc_aNSC@meta.data

print(ModuleRadarPlot(
  exc_aNSC,
  group.by = 'sample_name',
  barcodes = exc_aNSC@meta.data %>% subset(celltype == 'EXC_GLU-8') %>% rownames(),
  axis.label.size=4,
  grid.label.size=4
))

modules <- GetModules(exc_aNSC)

table(modules$module)
