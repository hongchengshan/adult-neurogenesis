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
library(Matrix)
library(DoubletFinder)

resolve_doubletfinder_function <- function(legacy_name, current_name) {
  exports <- getNamespaceExports("DoubletFinder")
  if (legacy_name %in% exports) return(getExportedValue("DoubletFinder", legacy_name))
  if (current_name %in% exports) {
    candidate <- getExportedValue("DoubletFinder", current_name)
    if (identical(current_name, "doubletFinder") && is.null(formals(candidate)$reuse.pANN)) {
      stop("This DoubletFinder version requires reuse.pANN = NULL. The original analysis uses FALSE. Use the original-compatible DoubletFinder environment; the parameter is not changed automatically.")
    }
    return(candidate)
  }
  stop("Required DoubletFinder function is unavailable: ", legacy_name, " / ", current_name)
}
paramSweep_v3 <- resolve_doubletfinder_function("paramSweep_v3", "paramSweep")
doubletFinder_v3 <- resolve_doubletfinder_function("doubletFinder_v3", "doubletFinder")

coerce_rna_counts_sparse <- function(obj) {
  if ("LayerData" %in% getNamespaceExports("SeuratObject")) {
    count_layers <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
    if (inherits(obj[["RNA"]], "Assay5") && !identical(count_layers, "counts")) {
      obj[["RNA"]] <- SeuratObject::JoinLayers(obj[["RNA"]], layers = "counts", new = "counts")
    }
    counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
    SeuratObject::LayerData(obj, assay = "RNA", layer = "counts") <- as(counts, "dgCMatrix")
  } else {
    counts <- Seurat::GetAssayData(obj, assay = "RNA", slot = "counts")
    obj <- Seurat::SetAssayData(obj, assay = "RNA", slot = "counts", new.data = as(counts, "dgCMatrix"))
  }
  obj
}

pica_serica_brain_obj <- .magpie_metadata(readRDS(.magpie_input('/data/work/pica_serica/data/pica_serica_9samples_rawdata.rds')))

Idents(pica_serica_brain_obj) <- pica_serica_brain_obj$`sample`

seurat_list <- SplitObject(pica_serica_brain_obj, split.by = "sample")

names(seurat_list)

ribosomal_genes <- read.table(
  .magpie_input("/data/work/pica_serica/01_ribosome_gene_list.txt"),
  header = FALSE, quote = ""
)$V1

append_gene_set_percentage <- function(seurat_object, gene_set, set_label) {
  matched_genes <- intersect(rownames(seurat_object), gene_set)
  seurat_object[[set_label]] <- PercentageFeatureSet(seurat_object, features = matched_genes)
  seurat_object
}

sample_to_run <- "LDVR"
obj <- seurat_list[[sample_to_run]]

obj <- coerce_rna_counts_sparse(obj)

message("Processing single sample: ", sample_to_run)

obj <- NormalizeData(obj, normalization.method = "LogNormalize", assay = "RNA")
obj <- FindVariableFeatures(obj, assay = "RNA", nfeatures = 3000, selection.method = "vst")

obj <- append_gene_set_percentage(obj, ribosomal_genes, "percent.ribo")

obj <- ScaleData(obj)

obj <- RunPCA(obj, npcs = 30)
obj <- FindNeighbors(obj, dims = 1:10)
obj <- FindClusters(obj, resolution = 0.5)
obj <- RunUMAP(obj, dims = 1:10)

sweep.res <- paramSweep_v3(obj, PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res)
bcmvn <- find.pK(sweep.stats)

pK_best <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

annotations <- obj$seurat_clusters
homotypic_prop <- modelHomotypic(annotations)

n_exp <- round(0.05 * ncol(obj))
n_exp_adj <- round(n_exp * (1 - homotypic_prop))

obj <- doubletFinder_v3(
  obj,
  PCs = 1:10,
  pN = 0.25,
  pK = pK_best,
  nExp = n_exp_adj,
  reuse.pANN = FALSE,
  sct = FALSE
)

df_class_col <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
df_pann_col  <- grep("pANN", colnames(obj@meta.data), value = TRUE)

obj$doublet_class <- obj@meta.data[, df_class_col]
obj$doublet_score <- obj@meta.data[, df_pann_col]

dir.create("/data/work/pica_serica/data", recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, file = paste0("/data/work/pica_serica/data/", sample_to_run, "_doubletfinder_test.rds"))

obj

table(obj$doublet_class)

ribosomal_genes <- read.table(
  .magpie_input("/data/work/pica_serica/01_ribosome_gene_list.txt"),
  header = FALSE, quote = ""
)$V1

append_gene_set_percentage <- function(seurat_object, gene_set, set_label) {
  matched_genes <- intersect(rownames(seurat_object), gene_set)
  seurat_object[[set_label]] <- PercentageFeatureSet(seurat_object, features = matched_genes)
  seurat_object
}

pcs_use <- 1:10
doublet_rate_assumed <- 0.05
out_dir <- "/data/work/pica_serica/data/doubletfinder_9samples"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

processed_samples <- list()
summary_list <- list()

for (sample_name in names(seurat_list)) {

  message("\n===== Processing sample: ", sample_name, " =====")
  obj <- seurat_list[[sample_name]]

  obj <- coerce_rna_counts_sparse(obj)

  obj <- NormalizeData(obj, normalization.method = "LogNormalize", assay = "RNA")
  obj <- FindVariableFeatures(obj, assay = "RNA", nfeatures = 3000, selection.method = "vst")

  obj <- append_gene_set_percentage(obj, ribosomal_genes, "percent.ribo")

  obj <- ScaleData(obj)

  obj <- RunPCA(obj, npcs = max(pcs_use))
  obj <- FindNeighbors(obj, dims = pcs_use)
  obj <- FindClusters(obj, resolution = 0.5)
  obj <- RunUMAP(obj, dims = pcs_use)

  sweep.res <- paramSweep_v3(obj, PCs = pcs_use, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res)
  bcmvn <- find.pK(sweep.stats)

  pK_best <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

  annotations <- obj$seurat_clusters
  homotypic_prop <- modelHomotypic(annotations)

  n_exp <- round(doublet_rate_assumed * ncol(obj))
  n_exp_adj <- round(n_exp * (1 - homotypic_prop))

  obj <- doubletFinder_v3(
    obj,
    PCs = pcs_use,
    pN = 0.25,
    pK = pK_best,
    nExp = n_exp_adj,
    reuse.pANN = FALSE,
    sct = FALSE
  )

  df_class_col <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
  df_pann_col  <- grep("pANN", colnames(obj@meta.data), value = TRUE)

  obj$doublet_class <- obj@meta.data[, df_class_col]
  obj$doublet_score <- obj@meta.data[, df_pann_col]

  saveRDS(obj, file = file.path(out_dir, paste0(sample_name, "_doubletfinder.rds")))

  n_doublet <- sum(obj$doublet_class == "Doublet", na.rm = TRUE)
  n_singlet <- sum(obj$doublet_class == "Singlet", na.rm = TRUE)
  n_total   <- ncol(obj)
  rate_pct  <- round(100 * n_doublet / n_total, 3)

  summary_list[[sample_name]] <- data.frame(
    sample = sample_name,
    n_cells = n_total,
    pK_best = pK_best,
    homotypic_prop = homotypic_prop,
    nExp_raw = n_exp,
    nExp_adj = n_exp_adj,
    n_doublet = n_doublet,
    n_singlet = n_singlet,
    doublet_pct = rate_pct,
    stringsAsFactors = FALSE
  )

  processed_samples[[sample_name]] <- obj
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file = file.path(out_dir, "doubletfinder_summary.csv"), row.names = FALSE)

library(Seurat)

in_dir  <- "/data/work/pica_serica/data/doubletfinder_9samples"
out_rds <- "/data/work/pica_serica/data/pica_serica_9samples_singlet_merged.rds"

rds_files <- list.files(
  in_dir,
  pattern = "_doubletfinder\\.rds$",
  full.names = TRUE
)

stopifnot(length(rds_files) > 0)

singlet_list <- list()

for (f in rds_files) {

  message("Loading: ", basename(f))
  obj <- readRDS(f)

  if (!"doublet_class" %in% colnames(obj@meta.data)) {
    stop("doublet_class not found in: ", f)
  }

  obj_singlet <- subset(obj, subset = doublet_class == "Singlet")

  if (!"sample" %in% colnames(obj_singlet@meta.data)) {
    obj_singlet$sample <- gsub("_doubletfinder.rds", "", basename(f))
  }

  singlet_list[[obj_singlet$sample[1]]] <- obj_singlet
}

merged_singlet <- merge(
  x = singlet_list[[1]],
  y = singlet_list[-1],
  add.cell.ids = names(singlet_list),
  project = "pica_serica_singlet"
)

saveRDS(merged_singlet, file = out_rds)

merged_singlet

merged_singlet@meta.data
