#!/usr/bin/env Rscript

.script_file <- local({
  sourced <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  if (length(sourced)) return(normalizePath(tail(sourced, 1)[[1]]))
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(arg)) stop("Run with Rscript or source this file by path.", call. = FALSE)
  normalizePath(sub("^--file=", "", arg[[1]]))
})
source(file.path(dirname(.script_file), "trajectory_runtime.R"))

library(Seurat)
library(monocle3)
library(scales)
library(ggplot2)
library(dplyr)
library(SummarizedExperiment)

NSC_lineage <- readRDS('/data/work/scenic/hecker/hecker_NSC_lineage.rds')
DefaultAssay(NSC_lineage) <- "RNA"
expression_matrix = GetAssayData(NSC_lineage, assay = "RNA", slot = "counts")
cell_metadata = data.frame(NSC_lineage@meta.data)
gene_annotation = data.frame(gene_short_name = row.names(NSC_lineage))
require_columns(cell_metadata, c("celltype_final", "seurat_clusters"), "NSC_lineage metadata")
ensure_output_parent("/data/work/plot/NSC_monocle3_pseudotime.pdf")

rownames(gene_annotation) =row.names(NSC_lineage)
cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata[colnames(expression_matrix), , drop = FALSE],
                         gene_metadata = gene_annotation)

cds

class(cds)

colnames(colData(cds))

table(colData(cds)$seurat_clusters, useNA = "ifany")

vals <- colData(cds)$seurat_clusters
cells_11 <- colnames(cds)[as.character(vals) %in% c( "11")]

cat("Total number of extracted cells: ", length(cells_11), "\n")
head(cells_11)

cells_11

cds <- preprocess_cds(cds, num_dim = 100)

cds <- reduce_dimension(cds)

colnames(colData(cds))[colnames(colData(cds)) == "sample_name"] <- "sample_name_orig"

colnames(colData(cds)) <- make.unique(colnames(colData(cds)))

cds <- cluster_cells(cds, reduction_method = "UMAP")

cds <- learn_graph(cds)

get_earliest_principal_node <- function(cds, cell_type="NSC"){
  cell_ids <- which(colData(cds)[, "celltype_final"] == cell_type)
  if (!length(cell_ids)) stop("No cells match the original root cell type: ", cell_type, call. = FALSE)
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), , drop = FALSE])
  root_pr_nodes <- root_node_from_assignments(closest_vertex, cell_ids, igraph::V(principal_graph(cds)[["UMAP"]])$name)
  return(root_pr_nodes)
}

root_node <- get_earliest_principal_node(cds, cell_type = "NSC")
cds <- order_cells(cds, root_pr_nodes = root_node)

p_pseudotime <- plot_cells(cds, color_cells_by = "pseudotime",   cell_size = 1,
           show_trajectory_graph=F)
print(p_pseudotime)
ggsave("/data/work/plot/NSC_monocle3_pseudotime.pdf", plot = p_pseudotime, width =5.5, height = 4.5)

pt <- pseudotime(cds)

pseudotime_df <- data.frame(
  cell_id = names(pt),
  pseudotime = as.numeric(pt),
  row.names = NULL
)

pseudotime_df$celltype_final <- colData(cds)[pseudotime_df$cell_id, "celltype_final"]

write.csv(
  pseudotime_df,
  file = "cds_pseudotime.csv",
  row.names = FALSE
)

original_celltype_levels <- c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
unknown_celltypes <- setdiff(unique(as.character(colData(cds)$celltype_final)), original_celltype_levels)
if (length(unknown_celltypes)) stop("Unexpected celltype_final labels: ", paste(unknown_celltypes, collapse = ", "), call. = FALSE)
colData(cds)$celltype_final <- factor(
  colData(cds)$celltype_final,
  levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
)

cell_colors <- c(
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'EXC_GLU-8' = '#F0C889',
'neuroblast' = '#B5D9CD'
)

p <- plot_cells(
  cds,
  reduction_method = "UMAP",
  color_cells_by = "celltype_final",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 1
) +
  scale_color_manual(
    values = cell_colors,
    breaks = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8"),
    drop = FALSE
  )

print(p)
ggsave("/data/work/plot/NSC_monocle3_celltypefinal.pdf", plot = p, width =6, height = 5)

plot_cells(cds, label_groups_by_cluster=FALSE,  color_cells_by = "seurat_clusters",show_trajectory_graph=F)

plot_cells(cds, label_groups_by_cluster=FALSE,  color_cells_by = "celltype_final",show_trajectory_graph=F)

plot_cells(cds, color_cells_by = "pseudotime",
           show_trajectory_graph=F)

saveRDS(cds, file = "cds_monocle3_NSC.rds")
