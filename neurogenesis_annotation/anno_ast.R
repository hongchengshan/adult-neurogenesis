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

library("tidyverse")
library("cowplot")
library("patchwork")

species_colors <- c(
'pica_serica' = '#F5B3CC',
'chicken' = '#F8BA9E',
'zebra_finch' = '#EE5D7F'
)

cell_colors <- c(
'astrocyte' = '#FF6B95',
'Cycling_NSC_G2M' = '#e1a4c6',
'Cycling_progenitor_S' = '#B2E5FB',
'Developmental_progenitor_like' = '#F6C418',
'Endothelial' = '#c7deef',
'Ependymal' = '#E45A5F',
'GFAP+_radial_glia_like' = '#edeaa4',
'NSC_radial_glia_like' = '#F19294'
)

for (output_dir in c("/data/work/scanvi", "/data/work/plot", "/data/work/hdWGCNA", "/data/work/scenic/hecker", "/data/output")) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)
if (sum(c("--prepare", "--local", "--predicted") %in% args) > 1L) {
  stop("Select only one of --prepare, --local and --predicted.")
}
if ("--prepare" %in% args) {
  dev_total <- readRDS('/data/input/Files/ResultData/Notebook/NB2026032419203500478056/bassi_chicken_dev_total_cells.rds')

  table(dev_total$class)

  colnames(dev_total@meta.data)

  regions_to_keep <- c("Glial_PCs_Astro","Ependymal","Ependymal_PCs")

  dev_ast <- subset(dev_total, subset = class %in% regions_to_keep)

  table(dev_ast$class)

  saveRDS(dev_ast, file = "/data/work/dev_ast.rds")

  dev_ast

  if ("--check-reference" %in% commandArgs(trailingOnly = TRUE)) {
    meta_chicken <- read.csv("/data/work/Gg_dev_all_snRNA_seq_meta.csv",
                             stringsAsFactors = FALSE,
                             check.names = FALSE)

    common_cells <- intersect(Cells(dev_total), meta_chicken$cells)

    dev_total <- subset(dev_total, cells = common_cells)

    dev_total

    cols_to_add <- c(
      "individual"
    )

    rownames(meta_chicken) <- meta_chicken$cells
    meta_combined <- dev_total@meta.data
    meta_chicken_aligned <- meta_chicken[rownames(meta_combined), , drop = FALSE]

    cols_exist <- intersect(cols_to_add, colnames(meta_chicken_aligned))

    for (col in cols_exist) {
      dev_total@meta.data[[col]] <- meta_chicken_aligned[[col]]
    }

    ref <- readRDS("/data/work/Gg_dev_all_snRNA_seq_srt.rds")
  }
} else {
  if ("--predicted" %in% args) {
    combined_ast <- readRDS('/data/work/scanvi/combined_ast_three_species_predicted.rds')

    combined_ast

    combined_ast

    combined_ast
  } else {
    combined_ast <- readRDS('/data/input/Files/data_transfer/shanhongcheng/shanhongcheng/intergation_four_species/NB2026032509223924981156/four_species_ast_obj_individual_label_transfer.rds')

    if ("--local" %in% args) {
      dev_ast <- readRDS('/data/work/dev_ast_unannotated.rds')
    } else {
      dev_ast <- readRDS('/data/input/Files/data_transfer/shanhongcheng/shanhongcheng/intergation_four_species/NB2026032509223924981156/dev_ast_unannotated.rds')
    }

    levels(dev_ast$seurat_clusters)

    dev_ast$celltype_annot <- NA

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("10")] <- "NSC_radial_glia_like"
    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("13")] <- "GFAP+_radial_glia_like"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("17")] <- "Cycling_NSC_G2M"
    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("18")] <- "Cycling_progenitor_S"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("11")] <- "Mature_astrocyte"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("0","9")] <- "Immature_glia_like"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("5", "6")] <- "Developing_astroglial_transitional"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("3", "4")] <- "ECM_enriched_vascular_associated_astroglia"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("7", "8", "14", "15","19", "23")] <- "Developmental_progenitor_like"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("20","12", "16",  "21", "24")] <- "Ependymal"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("25")] <- "Endothelial"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("1", "2","22" )] <- "Unresolved"

    dev_ast$celltype_annot <- factor(dev_ast$celltype_annot)

    table(dev_ast$seurat_clusters, dev_ast$celltype_annot)

    DimPlot(dev_ast, group.by = "celltype_annot", label = TRUE, repel = TRUE)

    levels(dev_ast$seurat_clusters)

    dev_ast$celltype_annot <- NA

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("10")] <- "NSC_radial_glia_like"
    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("13")] <- "GFAP+_radial_glia_like"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("17")] <- "Cycling_NSC_G2M"
    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("18")] <- "Cycling_progenitor_S"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("0","3","1", "2","22", "4","5", "6","9","11")] <- "astrocyte"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("7", "8", "14", "15","19", "23")] <- "Developmental_progenitor_like"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("20","12", "16",  "21", "24")] <- "Ependymal"

    dev_ast$celltype_annot[dev_ast$seurat_clusters %in% c("25")] <- "Endothelial"

    dev_ast$celltype_annot <- factor(dev_ast$celltype_annot)

    table(dev_ast$seurat_clusters, dev_ast$celltype_annot)

    DimPlot(dev_ast, group.by = "celltype_annot", label = TRUE, repel = TRUE)

    saveRDS(dev_ast, file = '/data/work/scanvi/dev_ast_annotated.rds')

    combined_ast

    Idents(combined_ast) <- combined_ast$`seurat_clusters`

    downsampled_cells <- c()

    annotations <- unique(combined_ast@meta.data$seurat_clusters)

    for (annotation in annotations) {
        cells_in_cluster <- WhichCells(combined_ast, ident = annotation)

        if (length(cells_in_cluster) > 100) {
            set.seed(42)
            sampled_cells <- sample(cells_in_cluster, 100)
        } else {
            sampled_cells <- cells_in_cluster
        }

        downsampled_cells <- c(downsampled_cells, sampled_cells)
    }

    combined_ast_sub <- subset(combined_ast, cells = downsampled_cells)

    Idents(dev_ast) <- dev_ast$`celltype_annot`

    downsampled_cells <- c()

    annotations <- unique(dev_ast@meta.data$celltype_annot)

    for (annotation in annotations) {
        cells_in_cluster <- WhichCells(dev_ast, ident = annotation)

        if (length(cells_in_cluster) > 100) {
            set.seed(42)
            sampled_cells <- sample(cells_in_cluster, 100)
        } else {
            sampled_cells <- cells_in_cluster
        }

        downsampled_cells <- c(downsampled_cells, sampled_cells)
    }

    dev_ast_sub <- subset(dev_ast, cells = downsampled_cells)

    DefaultAssay(combined_ast) <- "RNA"

    DefaultAssay(dev_ast) <- "RNA"

    common_genes <- rownames(combined_ast_sub)[rownames(combined_ast_sub) %in% rownames(dev_ast)]
    length(common_genes)

    length(common_genes)

    common_genes <- rownames(combined_ast)[rownames(combined_ast) %in% rownames(dev_ast)]
    length(common_genes)
    combined_ast <- combined_ast[rownames(combined_ast) %in% common_genes,]
    dev_ast <- dev_ast[rownames(dev_ast) %in% common_genes,]
    DefaultAssay(combined_ast) <- "RNA"
    features <- rownames(combined_ast)
    anchors <- FindTransferAnchors(reference = dev_ast, query = combined_ast,
                                   features = features)
    predictions <- TransferData(anchorset = anchors, refdata = dev_ast$celltype_annot)
    combined_ast <- AddMetaData(object = combined_ast, metadata = predictions)

    saveRDS(combined_ast, file = '/data/output/four_species_ast_obj_individual_label_transfer.rds')
  }

  combined_ast <- .recover_individual(combined_ast)
  combined_ast$species <- NA
  combined_ast$species[combined_ast$individual == "CHK 051022 F3"] <- "chicken"
  combined_ast$species[combined_ast$individual == "CHK 170719 F3"] <- "chicken"
  combined_ast$species[combined_ast$individual == "CHK 170719 F4"] <- "chicken"
  combined_ast$species[combined_ast$individual == "CHK 170719 M1"] <- "chicken"
  combined_ast$species[combined_ast$individual == "CHK 170719 M2"] <- "chicken"
  combined_ast$species[combined_ast$individual == "pica_adult"] <- "pica_serica"
  combined_ast$species[combined_ast$individual == "pica_juvenile"] <- "pica_serica"
  combined_ast$species[combined_ast$individual == "ZF2"] <- "zebra_finch"
  combined_ast$species[combined_ast$individual == "sample_1_whole_telencephalon"] <- "chicken"
  combined_ast$species[combined_ast$individual == "sample_2_coronal_section"] <- "chicken"
  combined_ast$species[combined_ast$individual == "ZF1"] <- "zebra_finch"
  if (anyNA(combined_ast$species)) {
    .unknown_ids <- unique(as.character(combined_ast$individual[is.na(combined_ast$species)]))
    warning("Unmapped individual IDs, retained under the original state selection: ",
            paste(.unknown_ids, collapse = ", "), ". Check specimen provenance before pooling.")
  }

  combined_ast_three_species <- subset(
    combined_ast,
    subset = predicted.id %in% c("astrocyte","Developmental_progenitor_like","Ependymal","NSC_radial_glia_like")
  )

  combined_ast_three_species

  combined_ast_three_species

  table(combined_ast_three_species$predicted.id)

  combined_ast_three_species_predicted <- subset(
    combined_ast_three_species,
    subset = prediction.score.max > 0.8
  )

  combined_ast_three_species_predicted

  saveRDS(combined_ast_three_species_predicted,
          file = "/data/work/scanvi/combined_ast_three_species_predicted_filtered.rds")

  saveRDS(combined_ast_three_species,
          file = "/data/work/scanvi/combined_ast_three_species_predicted_labels.rds")

  nsc_cells <- subset(
    combined_ast,
    subset = prediction.score.max > 0.8 & predicted.id == "NSC_radial_glia_like"
  )

  nsc_cells$celltype_final <- "NSC"

  aNSC_cells <- subset(
    combined_ast,
    subset = prediction.score.max > 0.8 & predicted.id == "Developmental_progenitor_like"
  )

  aNSC_cells$celltype_final <- "aNSC"

  saveRDS(nsc_cells, file = '/data/work/hdWGCNA/NSC_fourspecies.rds')

  saveRDS(aNSC_cells, file = '/data/work/hdWGCNA/aNSC_fourspecies.rds')

  aNSC_cells

  table(aNSC_cells$individual)

  table(nsc_cells$individual)

  nsc_cells

  colnames(nsc_cells@meta.data)

  table(aNSC_cells$species)

  table(nsc_cells$species)

  if ("--export-hecker" %in% commandArgs(trailingOnly = TRUE)) {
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

    cell_to_keep <- c("sample_2_coronal_section","sample_1_whole_telencephalon")

    aNSC_hecker <- select_source_ids(aNSC_cells, cell_to_keep)

    table(aNSC_hecker$celltype)

    cell_to_keep <- c("sample_2_coronal_section","sample_1_whole_telencephalon")

    NSC_hecker <- select_source_ids(nsc_cells, cell_to_keep)

    table(NSC_hecker$celltype)

    saveRDS(NSC_hecker, file = '/data/work/scenic/hecker/NSC_hecker.rds')

    saveRDS(aNSC_hecker, file = '/data/work/scenic/hecker/aNSC_hecker.rds')
  }

  .export_plot <- DimPlot(
    combined_ast_three_species,
    reduction = "umap",
    group.by = "species",
    label = FALSE,
    repel = TRUE,
    pt.size = 0.9,
    cols = species_colors
  )
  ggsave(plot = .export_plot, "/data/work/combined_AST_three_species.png",bg = "transparent", dpi=600, width =6.5, height = 6)

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "predicted.id",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  )

  DimPlot(
    combined_ast_three_species,
    reduction = "umap",
    group.by = "predicted.id",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  )

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "predicted.id",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  )

  p2 <- DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "individual",
    label = TRUE,
    repel = TRUE,
      raster=FALSE,

    pt.size = 0.3
  ) + ggtitle("UMAP by prefixed CHOIR clusters")
  p2

  head(combined_ast@meta.data)

  if ("class" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "class",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: class.")
  }

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "predicted.id",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  )

  .export_plot <- DimPlot(
    combined_ast_three_species,
    reduction = "umap",
    group.by = "predicted.id",
      cols = cell_colors,
    label = FALSE,
    repel = TRUE,
    pt.size = 0.3
  )
  ggsave(plot = .export_plot, "/data/work/plot/combined_ast_three_species_prediction.id.png",bg = "transparent", dpi=600, width =8.5, height = 6)

  .export_plot <- FeaturePlot(combined_ast_three_species, features = "prediction.score.max")
  ggsave(plot = .export_plot, "/data/work/plot/combined_ast_three_species_prediction.score.max.png",bg = "transparent", dpi=600, width =6.5, height = 6)

  DefaultAssay(combined_ast_three_species) <- "RNA"

  nsc_genes <- list(c("SOX2","FABP7","HES1","HES5","VIM","NES","HOPX","ID1","ID3"))
  astro_genes <- list(c("AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","GLUL","APOE","ATP1A2"))
  cycle_genes <- list(c("MKI67","TOP2A","PCNA","UBE2C"))

  combined_ast_three_species <- AddModuleScore(combined_ast_three_species, features = nsc_genes, name = "NSCscore")
  combined_ast_three_species <- AddModuleScore(combined_ast_three_species, features = astro_genes, name = "AstroScore")
  combined_ast_three_species <- AddModuleScore(combined_ast_three_species, features = cycle_genes, name = "CycleScore")

  p1 <- ggplot()
  vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "NSCscore1"))

  p1 <- p1 + geom_violin(data = vln_data, aes(x = predicted.id, y = NSCscore1, fill = predicted.id), width = 1) +
    scale_fill_manual(values = cell_colors) +
    labs(x = "predicted.id", y = "NSCscore1")

  p1 <- p1 + geom_boxplot(data = vln_data, aes(x = predicted.id, y = NSCscore1, fill = predicted.id),
                          width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
    theme_classic()+ theme(legend.position = "none")

  ggsave(plot = p1, "/data/work/plot/NSCscore1_ggplot2_plain.pdf", width =7, height = 3)

  p1 <- ggplot()
  vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "AstroScore1"))

  p1 <- p1 + geom_violin(data = vln_data, aes(x = predicted.id, y = AstroScore1, fill = predicted.id), width = 1) +
    scale_fill_manual(values = cell_colors) +
    labs(x = "predicted.id", y = "AstroScore1")

  p1 <- p1 + geom_boxplot(data = vln_data, aes(x = predicted.id, y = AstroScore1, fill = predicted.id),
                          width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
    theme_classic()+ theme(legend.position = "none")

  ggsave(plot = p1, "/data/work/plot/AstroScore1_ggplot2_plain.pdf", width =7, height = 3)

  p1 <- ggplot()
  vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "CycleScore1"))

  p1 <- p1 + geom_violin(data = vln_data, aes(x = predicted.id, y = CycleScore1, fill = predicted.id), width = 1) +
    scale_fill_manual(values = cell_colors) +
    labs(x = "predicted.id", y = "CycleScore1")

  p1 <- p1 + geom_boxplot(data = vln_data, aes(x = predicted.id, y = CycleScore1, fill = predicted.id),
                          width = 0.2, position = position_dodge(0.9), outlier.shape = NA)+
    theme_classic()+ theme(legend.position = "none")

  ggsave(plot = p1, "/data/work/plot/CycleScore1_ggplot2_plain.pdf", width =7, height = 3)

  combined_ast_three_species

  VlnPlot(
    combined_ast_three_species,
    features = c(
      "NSCscore1",
      "AstroScore1",
      "CycleScore1"
    ),
    group.by = "predicted.id",
    pt.size = 0,
    ncol = 3
  )

  table(combined_ast_three_species$predicted.id)

  comparison_groups <- c("astrocyte", "Ependymal", "Developmental_progenitor_like", "NSC_radial_glia_like", "GFAP+_radial_glia_like", "Cycling_NSC_G2M")
  missing_groups <- setdiff(comparison_groups, as.character(combined_ast_three_species$predicted.id))
  if (length(missing_groups)) {
    warning("Original tests require groups absent from this subset. No comparison plots produced. Missing: ", paste(missing_groups, collapse = ", "))
  } else {
    library(ggplot2)
    library(ggpubr)

    vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "NSCscore1"))

    p1 <- ggplot(data = vln_data, aes(x = predicted.id, y = NSCscore1, fill = predicted.id)) +
      geom_violin(width = 1) +
      scale_fill_manual(values = cell_colors) +
      labs(x = "predicted.id", y = "NSCscore1") +

      geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
      theme_classic() +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
      ) +

      stat_compare_means(
       comparisons = list(
      c("Developmental_progenitor_like", "astrocyte"),
      c("Developmental_progenitor_like", "Ependymal"),
      c("Developmental_progenitor_like", "GFAP+_radial_glia_like"),
      c("NSC_radial_glia_like", "Cycling_NSC_G2M"),
      c("NSC_radial_glia_like", "astrocyte"),
      c("NSC_radial_glia_like", "GFAP+_radial_glia_like"),
      c("NSC_radial_glia_like", "Developmental_progenitor_like")
    ),
        method = "wilcox.test",
        label = "p.signif",
        hide.ns = TRUE,
        step.increase = 0.1,
        vjust = 0.5
      ) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))

    ggsave("/data/work/plot/NSCscore1_ggplot2.pdf", p1, width = 8, height = 4.5)

    library(ggplot2)
    library(ggpubr)

    vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "CycleScore1"))

    p1 <- ggplot(data = vln_data, aes(x = predicted.id, y = CycleScore1, fill = predicted.id)) +
      geom_violin(width = 1) +
      scale_fill_manual(values = cell_colors) +
      labs(x = "predicted.id", y = "CycleScore1") +

      geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
      theme_classic() +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
      ) +

      stat_compare_means(
        comparisons = list(
          c("Cycling_NSC_G2M", "astrocyte"),
          c("Cycling_NSC_G2M", "Developmental_progenitor_like"),
          c("Cycling_NSC_G2M", "Ependymal"),
          c("Cycling_NSC_G2M", "GFAP+_radial_glia_like"),
          c("Cycling_NSC_G2M", "NSC_radial_glia_like")
        ),
        method = "wilcox.test",
        label = "p.signif",
        hide.ns = TRUE,
        step.increase = 0.1,
        vjust = 0.5
      ) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.3)))

    ggsave("/data/work/plot/CycleScore1_ggplot2.pdf", p1, width = 8, height = 4.5)

    library(ggplot2)
    library(ggpubr)

    vln_data <- FetchData(combined_ast_three_species, vars = c("predicted.id", "AstroScore1"))

    p1 <- ggplot(data = vln_data, aes(x = predicted.id, y = AstroScore1, fill = predicted.id)) +
      geom_violin(width = 1) +
      scale_fill_manual(values = cell_colors) +
      labs(x = "predicted.id", y = "AstroScore1") +
      geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, alpha = 0.3) +
      theme_classic() +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
      ) +

      stat_compare_means(
        comparisons = list(
          c("astrocyte", "Cycling_NSC_G2M"),
          c("astrocyte", "Developmental_progenitor_like"),
          c("astrocyte", "Ependymal"),
          c("astrocyte", "GFAP+_radial_glia_like"),
          c("astrocyte", "NSC_radial_glia_like")
        ),
        method = "wilcox.test",
        label = "p.signif",
        hide.ns = TRUE,
        step.increase = 0.1,
        vjust = 0.5
      ) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))

    ggsave("/data/work/plot/AstroScore1_ggplot2.pdf", p1, width = 8, height = 4.5)
  }

  FeaturePlot(combined_ast, features = "prediction.score.max")

  table(combined_ast$predicted.id)

  FeaturePlot(combined_ast, features = "prediction.score.max")

  combined_ast

  if (!("--predicted" %in% args)) {
    .export_plot <- DimPlot(
      dev_ast,
      reduction = "umap",
         label = FALSE,
      group.by = "class",
      pt.size = 0.7
    )
    ggsave(plot = .export_plot, "/data/work/dev_ast_origial_label.png",bg = "transparent", dpi=600, width =7.5, height = 6)

    table(dev_ast$celltype_annot)

    .export_plot <- DimPlot(
      dev_ast,
      reduction = "umap",
         label = FALSE,
        cols = cell_colors,
      group.by = "celltype_annot",
      pt.size = 0.3
    )
    ggsave(plot = .export_plot, "/data/work/plot/dev_ast_reanno_nolabel.png",bg = "transparent", dpi=600, width =8.5, height = 6)

    .export_plot <- DimPlot(
      dev_ast,
      reduction = "umap",
         label = TRUE,
        cols = cell_colors,
      group.by = "celltype_annot",
      pt.size = 0.3
    )
    ggsave(plot = .export_plot, "/data/work/plot/dev_ast_reanno.png",bg = "transparent", dpi=600, width =8.5, height = 6)

    .export_plot <- DimPlot(
      dev_ast,
      reduction = "umap",
         label = FALSE,
      group.by = "seurat_clusters",
      pt.size = 0.7
    )
    ggsave(plot = .export_plot, "/data/work/plot/dev_ast_seurat_clusters.png",bg = "transparent", dpi=600, width =7, height = 6)

    DimPlot(
      dev_ast,
      reduction = "umap",
      group.by = "class",
      pt.size = 0.8
    )

    DefaultAssay(dev_ast)  <- "RNA"

    nsc_genes <- list(c("SOX2","FABP7","HES1","HES5","VIM","NES","HOPX","ID1","ID3"))
    astro_genes <- list(c("AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","GLUL","APOE","ATP1A2"))
    ipc_genes <- list(c("ASCL1","EOMES","TBR2","DLL1","NEUROD1"))
    cycle_genes <- list(c("MKI67","TOP2A","PCNA","UBE2C"))

    dev_ast <- AddModuleScore(dev_ast, features = nsc_genes, name = "NSCscore")
    dev_ast <- AddModuleScore(dev_ast, features = astro_genes, name = "AstroScore")
    dev_ast <- AddModuleScore(dev_ast, features = ipc_genes, name = "IPCscore")
    dev_ast <- AddModuleScore(dev_ast, features = cycle_genes, name = "CycleScore")

    FeaturePlot(dev_ast, features = "GFAP")

    FeaturePlot(dev_ast, features = "SLC1A3")

    Idents(dev_ast) <- dev_ast$`seurat_clusters`
    dev_ast.markers <- FindAllMarkers(dev_ast, only.pos = TRUE)
    markers <- dev_ast.markers %>%
        group_by(cluster) %>%
        dplyr::filter(avg_log2FC >0.5) %>%
        dplyr::filter(p_val_adj <0.05)
    write.csv(markers, file = "/data/work/dev_ast_DEG.csv")

    markers <- dev_ast.markers %>%
        group_by(cluster) %>%
        dplyr::filter(avg_log2FC >0.5) %>%
        dplyr::filter(p_val_adj <0.05)
    write.csv(markers, file = "/data/work/dev_ast_DEG.csv")

    FeaturePlot(dev_ast, features = c("NSCscore1","AstroScore1","IPCscore1","CycleScore1"))
    VlnPlot(dev_ast, features = c("NSCscore1","AstroScore1","IPCscore1","CycleScore1"), group.by = "seurat_clusters")

    if ("predicted.id" %in% colnames(combined_ast_sub@meta.data)) {
      DimPlot(
        combined_ast_sub,
        reduction = "umap",
        group.by = "predicted.id",
        label = TRUE,
        repel = TRUE,
        pt.size = 0.3
      )
    } else {
      warning("Diagnostic skipped. Missing field: predicted.id.")
    }

    if ("predicted.id" %in% colnames(combined_ast_sub@meta.data)) {
      DimPlot(
        combined_ast_sub,
        reduction = "umap",
        group.by = "predicted.id",
        label = TRUE,
        repel = TRUE,
        pt.size = 0.3
      )
    } else {
      warning("Diagnostic skipped. Missing field: predicted.id.")
    }

    if ("prediction.score.max" %in% colnames(combined_ast_sub@meta.data)) {
      FeaturePlot(combined_ast_sub, features = "prediction.score.max")
    }
  }

  p1 <- DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "species",
    pt.size = 0.3
  ) + ggtitle("CCA integrated UMAP by species")

  colnames(combined_ast@meta.data)

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "seurat_clusters",
    pt.size = 0.3
  ) + ggtitle("CCA integrated UMAP by species")

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "species",
    pt.size = 0.3
  ) + ggtitle("CCA integrated UMAP by species")

  if ("sample" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "sample",
      pt.size = 0.3
    ) + ggtitle("CCA integrated UMAP by species")
  } else {
    warning("Diagnostic skipped. Missing field: sample.")
  }

  if ("sample" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "sample",
      pt.size = 0.3
    ) + ggtitle("CCA integrated UMAP by species")
  } else {
    warning("Diagnostic skipped. Missing field: sample.")
  }

  p1

  if ("CHOIR_clusters_0.05" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "CHOIR_clusters_0.05",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: CHOIR_clusters_0.05.")
  }

  if ("Tissue" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "Tissue",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: Tissue.")
  }

  if ("sampleName" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "sampleName",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: sampleName.")
  }

  if ("sample" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "sample",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: sample.")
  }

  if ("individual" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "individual",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: individual.")
  }

  if ("Tissue" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "Tissue",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: Tissue.")
  }

  if ("Tissue" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "Tissue",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: Tissue.")
  }

  FeaturePlot(combined_ast, features = "SLC1A3")

  FeaturePlot(combined_ast, features = "SOX2")

  if ("library" %in% colnames(combined_ast@meta.data)) {
    FeaturePlot(combined_ast, features = "library")
  }

  DefaultAssay(combined_ast)  <- "RNA"

  FeaturePlot(combined_ast, features = "TOP2A")

  nsc_genes <- list(c("SOX2","FABP7","HES1","HES5","VIM","NES","HOPX","ID1","ID3"))
  astro_genes <- list(c("AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","GLUL","APOE","ATP1A2"))
  cycle_genes <- list(c("MKI67","TOP2A","PCNA","UBE2C"))

  combined_ast <- AddModuleScore(combined_ast, features = nsc_genes, name = "NSCscore")
  combined_ast <- AddModuleScore(combined_ast, features = astro_genes, name = "AstroScore")
  combined_ast <- AddModuleScore(combined_ast, features = cycle_genes, name = "CycleScore")

  if ("IPCscore1" %in% colnames(combined_ast@meta.data)) {
    FeaturePlot(combined_ast, features = c("NSCscore1","AstroScore1","IPCscore1","CycleScore1"))
    VlnPlot(combined_ast, features = c("NSCscore1","AstroScore1","IPCscore1","CycleScore1"), group.by = "seurat_clusters")
  } else {
    warning("Diagnostic skipped. The query has no IPCscore1 column.")
  }

  table(combined_ast$seurat_clusters)

  DimPlot(
    combined_ast,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3
  )

  VlnPlot(combined_ast, features = c("nCount_RNA"), group.by = "seurat_clusters")

  VlnPlot(combined_ast, features = c("nFeature_RNA"), group.by = "seurat_clusters")

  FeaturePlot(combined_ast, features = "VCAN")

  FeaturePlot(combined_ast, features = "VCAN")

  FeaturePlot(combined_ast, features = "SPEF2")

  options(repr.plot.width = 15, repr.plot.height = 9)

  if ("library" %in% colnames(combined_ast@meta.data)) {
    p2 <- DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "library",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
    ggsave(
      filename = "/data/work/p2_ast_library.pdf",
      plot = p2,
      width = 18,
      height = 9
    )
  }

  if ("sample" %in% colnames(combined_ast@meta.data)) {
    DimPlot(
      combined_ast,
      reduction = "umap",
      group.by = "sample",
      label = TRUE,
      repel = TRUE,
      pt.size = 0.3
    )
  } else {
    warning("Diagnostic skipped. Missing field: sample.")
  }
}
