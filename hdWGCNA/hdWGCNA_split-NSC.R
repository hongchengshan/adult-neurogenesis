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

print(DimPlot(seurat_obj, reduction = "umap", label = TRUE,group.by = "celltype_final"))

DefaultAssay(seurat_obj) <- "RNA"

exc_NSC <- subset(
  seurat_obj,
  subset = celltype_final == "NSC"
)

exc_NSC$wgcna_group <- "NSC"

print(exc_NSC)

exc_NSC <- SetupForWGCNA(
  exc_NSC,
  gene_select = "fraction",
  fraction = 0.05,
  wgcna_name = "NSC_hdWGCNA"
)

exc_NSC$wgcna_group <- "NSC"

exc_NSC <- MetacellsByGroups(
  seurat_obj = exc_NSC,
  group.by = c("wgcna_group",  "individual"),
  reduction = "pca",
  k = 25,
  max_shared = 10,
  ident.group = "wgcna_group"
)

exc_NSC <- NormalizeMetacells(exc_NSC)

m_obj <- GetMetacellObject(exc_NSC)

colnames(m_obj@meta.data)
table(m_obj$wgcna_group)

exc_NSC <- SetDatExpr(
  exc_NSC,
  group_name = "NSC",
  group.by = "wgcna_group",
  assay = "RNA",
  slot = "data"
)

exc_NSC <- TestSoftPowers(
  exc_NSC,
  networkType = "signed"
)

plot_list <- PlotSoftPowers(exc_NSC)
print(wrap_plots(plot_list, ncol = 2))

soft_power <- 1

exc_NSC <- ConstructNetwork(
  exc_NSC,
  soft_power = soft_power,
  setDatExpr = FALSE,
  tom_name = "exc_NSC_TOM",
  overwrite_tom = TRUE
)

exc_NSC <- ModuleEigengenes(
  exc_NSC,
  group.by.vars = NULL
)

PlotDendrogram(exc_NSC, main='exc_NSC hdWGCNA Dendrogram')

exc_NSC <- ModuleConnectivity(
  exc_NSC,
  group.by = "wgcna_group",
  group_name = "NSC"
)

exc_NSC <- ResetModuleNames(
  exc_NSC,
  new_name = "NSC-M"
)

modules <- GetModules(exc_NSC)
hub_genes_top20 <- GetHubGenes(exc_NSC, n_hubs = 20)

hub_genes_top50 <- GetHubGenes(exc_NSC, n_hubs = 50)

p <- PlotKMEs(exc_NSC, ncol=5)

print(p)

write.csv(
  modules,
  "exc_NSC_hdWGCNA_all_genes_modules.csv",
  row.names = FALSE
)

write.csv(
  hub_genes_top20,
  "exc_NSC_hdWGCNA_hub_genes_top20.csv",
  row.names = FALSE
)

saveRDS(
  exc_NSC,
  "/data/work/hdWGCNA/exc_NSC_hdWGCNA_seurat_obj.rds"
)

write.csv(
  hub_genes_top50,
  "exc_NSC_hdWGCNA_hub_genes_top50.csv",
  row.names = FALSE
)

seurat_obj <- readRDS('/data/work/hdWGCNA/exc_NSC_hdWGCNA_seurat_obj.rds')

pdf(
  file =  "/data/work/plot/NSC-Module_Dendrogram_plot.pdf",
  width = 8,
  height = 4,
  useDingbats = FALSE
)
PlotDendrogram(seurat_obj, main='exc_NSC hdWGCNA Dendrogram')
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
  file =  "/data/work/plot/NSC-Module_umap_plot.pdf",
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

seurat_obj

library(UCell)

exc_NSC <- ModuleExprScore(
  exc_NSC,
  n_genes = 25,
  method='UCell'
)

exc_NSC@meta.data

print(ModuleRadarPlot(
  exc_NSC,
  group.by = 'sample_name',
  barcodes = exc_NSC@meta.data %>% subset(celltype == 'EXC_GLU-8') %>% rownames(),
  axis.label.size=4,
  grid.label.size=4
))

modules <- GetModules(exc_NSC)

table(modules$module)
