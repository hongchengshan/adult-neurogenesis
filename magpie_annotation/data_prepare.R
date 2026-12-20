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
sample_paths <- list(
  LDVR   = "/data/work/pica_serica/data/input/W202511170015174/Copy-scRNA-seq_v3/LDVR2025.6.17/output/filter_matrix",
  LHp    = "/data/work/pica_serica/data/input/W202511170015176/Copy-scRNA-seq_v3/LHp2025.6.17/output/filter_matrix",
  Lwulst = "/data/work/pica_serica/data/input/W202511170015175/Copy-scRNA-seq_v3/Lwulst2025.6.17/output/filter_matrix",
  RDVR  = "/data/work/pica_serica/data/input/W202511170015177/Copy-scRNA-seq_v3/RDVR2025.6.17/output/filter_matrix",
  RHp             = "/data/work/pica_serica/data/input/W202511170015179/Copy-scRNA-seq_v3/RHp/output/filter_matrix",
  RWulst          = "/data/work/pica_serica/data/input/W202511170015178/Copy-scRNA-seq_v3/RWulst/output/filter_matrix",
  yaDVR  = "/data/work/pica_serica/data/input/W202511170015180/Copy-scRNA-seq_v3/yaDVR2025.6.17/output/filter_matrix",
  yaHp   = "/data/work/pica_serica/data/input/W202511170015182/Copy-scRNA-seq_v3/yaHp2025.6.17/output/filter_matrix",
  yaWulst= "/data/work/pica_serica/data/input/W202511170015181/Copy-scRNA-seq_v3/yaWulst2025.6.17/output/filter_matrix"
)

read_one_sample <- function(sample_name, data.dir) {
  message("Reading sample: ", sample_name)

  mtx <- readMM(file.path(data.dir, "matrix.mtx.gz"))

  features <- read.delim(
    gzfile(file.path(data.dir, "features.tsv.gz")),
    header = FALSE, sep = "\t", stringsAsFactors = FALSE
  )
  gene_names <- features[[1]]

  barcodes <- read.delim(
    gzfile(file.path(data.dir, "barcodes.tsv.gz")),
    header = FALSE, sep = "\t", stringsAsFactors = FALSE
  )
  cell_names <- barcodes[[1]]

  rownames(mtx) <- gene_names
  colnames(mtx) <- cell_names

  obj <- CreateSeuratObject(
    counts = mtx,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )

  obj$sample  <- sample_name
  obj$Run_ID  <- sample_name

  return(obj)
}

seurat_list <- list()
for (nm in names(sample_paths)) {
  seurat_list[[nm]] <- read_one_sample(nm, .magpie_input(sample_paths[[nm]]))
}

seurat_list

samples <- names(seurat_list)

pica_serica_brain_obj <- seurat_list[[samples[1]]]

if (length(samples) > 1) {
  pica_serica_brain_obj <- merge(
    pica_serica_brain_obj,
    y = seurat_list[ samples[-1] ]
  )
}

pica_serica_brain_obj

pica_serica_brain_obj@meta.data

dir.create("/data/work/pica_serica/data", recursive = TRUE, showWarnings = FALSE)
saveRDS(pica_serica_brain_obj, file = "/data/work/pica_serica/data/pica_serica_9samples_rawdata.rds")

if (!("--raw-only" %in% commandArgs(trailingOnly = TRUE))) {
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

  ribosomal_genes <- read.table(
    .magpie_input("/data/work/pica_serica/01_ribosome_gene_list.txt"),
    header = FALSE,
    quote = ""
  )$V1

  append_gene_set_percentage <- function(seurat_object, gene_set, set_label) {
    matched_genes <- intersect(rownames(seurat_object), gene_set)
    seurat_object[[set_label]] <- PercentageFeatureSet(
      seurat_object,
      features = matched_genes
    )
    return(seurat_object)
  }

  processed_samples <- list()

  for (sample_name in names(seurat_list)) {

    message("Processing sample: ", sample_name)
    obj <- seurat_list[[sample_name]]

    obj <- NormalizeData(obj, normalization.method = "LogNormalize", assay = "RNA")
    obj <- FindVariableFeatures(obj, assay = "RNA", nfeatures = 3000, selection.method = "disp")
    obj <- ScaleData(obj)
    obj <- RunPCA(obj, npcs = 30)
    obj <- FindNeighbors(obj, dims = 1:10)
    obj <- FindClusters(obj, resolution = 0.5)
    obj <- RunUMAP(obj, dims = 1:10)

    obj <- append_gene_set_percentage(obj, ribosomal_genes, "percent.ribo")

    sweep.res <- paramSweep_v3(obj, PCs = 1:10, sct = FALSE)
    sweep.stats <- summarizeSweep(sweep.res)
    bcmvn <- find.pK(sweep.stats)

    pK_best <- as.numeric(as.character(
      bcmvn$pK[which.max(bcmvn$BCmetric)]
    ))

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
    df_pann_col <- grep("pANN", colnames(obj@meta.data), value = TRUE)

    obj$doublet_class <- obj@meta.data[, df_class_col]
    obj$doublet_score <- obj@meta.data[, df_pann_col]

    processed_samples[[sample_name]] <- obj
  }

  samples <- names(processed_samples)
  pica_serica_brain_obj <- processed_samples[[samples[1]]]

  if (length(samples) > 1) {
    pica_serica_brain_obj <- merge(
      pica_serica_brain_obj,
      y = processed_samples[ samples[-1] ]
    )
  }

  saveRDS(pica_serica_brain_obj, file = "/data/work/pica_serica/data/pica_serica_9samples_DoubletFinder_ribo.rds")
}
