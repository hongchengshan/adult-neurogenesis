#!/usr/bin/env Rscript

.args <- commandArgs(trailingOnly = TRUE)
.mode <- if (length(.args)) .args[[1L]] else "analysis"
.modes <- c("analysis", "dar", "pseudotime", "build", "split", "qc", "remerge", "sample-qc", "fragments", "coverage", "alternative", "help")
if (!.mode %in% .modes) {
  stop("Choose one mode: ", paste(.modes, collapse = ", "), call. = FALSE)
}
if (identical(.mode, "help")) {
  cat(paste(.modes, collapse = " | "), "\n")
  quit(status = 0)
}

.ensure_dir <- function(path) {
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create ", path)
}

library(Signac)
library(Seurat)
library(GenomicRanges)
library(Matrix)

library(ggplot2)

if (.mode %in% c("build", "remerge", "sample-qc", "coverage")) {
  if (length(.args) < 2L || !.args[[2L]] %in% c("csv", "gtf")) {
    stop("Specify annotation source: csv or gtf.")
  }
  if (.mode == "build" && (length(.args) < 3L || !.args[[3L]] %in% c("scenic", "hecker"))) {
    stop("Specify metadata source as the third argument: scenic or hecker.")
  }
  if (.mode == "build" && file.exists("/data/work/hecker/GSE262321_RAW/atac_subset.rds")) {
    stop("Existing atac_subset.rds retained. Use analysis for the existing object or archive it before rebuilding.")
  }
  data_dir <- "/data/work/scenic/atac"
  counts <- Read10X(
    data.dir = data_dir,
    gene.column = 1
  )

  frag1 <- "/data/work/hecker/GSE262321_RAW/GSM8163335_sample_1_whole_telencephalon_atac_fragments.tsv.gz"
  frag2 <- "/data/work/hecker/GSE262321_RAW/GSM8163336_sample_2_coronal_section_atac_fragments.tsv.gz"

  if (.args[[2L]] == "csv") {
    anno_df <- read.csv("chicken_gene_annotation.csv")

    library(GenomicRanges)
    library(IRanges)
    annotation <- GRanges(
      seqnames = anno_df$seqnames,
      ranges = IRanges(anno_df$start, anno_df$end),
      strand = anno_df$strand
    )
    mcols(annotation)$gene_id <- anno_df$gene_id
    mcols(annotation)$gene_biotype <- anno_df$gene_biotype
    mcols(annotation)$gene_name <- anno_df$gene_name

    head(annotation)
  } else {
    library(GenomicRanges)
    library(rtracklayer)
    gtf <- rtracklayer::import(
      "/data/work/scenic/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf"
    )

    library(Signac)
    annotation <- gtf

    head(annotation)
  }
  if (all(!startsWith(seqlevels(annotation), "chr"))) {
    seqlevels(annotation) <- paste0("chr", seqlevels(annotation))
  }

  barcodes <- read.delim("/data/work/scenic/atac/barcodes.tsv.gz", header = FALSE)
  cells1 <- grep("sample_1", barcodes$V1, value = TRUE)
  cells2 <- grep("sample_2", barcodes$V1, value = TRUE)

  head(cells1)

  counts1 <- counts[, cells1]
  counts2 <- counts[, cells2]

  colnames(counts1) <- gsub("___.*", "", colnames(counts1))

  head(colnames(counts1))

  annotation <- annotation[!is.na(start(annotation))]
  annotation <- annotation[start(annotation) > 0]
  annotation <- annotation[end(annotation) > start(annotation)]

  table(is.na(mcols(annotation)$gene_biotype))

  head(annotation)

  chrom_assay1 <- CreateChromatinAssay(
    counts = counts1,
    sep = c(":", "-"),
    fragments = frag1,
    annotation  = annotation
  )

  obj1 <- CreateSeuratObject(
    counts = chrom_assay1,
    assay = "peaks",
    project = "chicken_ATAC"
  )

  colnames(counts2) <- gsub("___.*", "", colnames(counts2))

  chrom_assay2 <- CreateChromatinAssay(
    counts = counts2,
    sep = c(":", "-"),
    fragments = frag2,
    annotation = annotation
  )
  chrom_assay2
  obj2 <- CreateSeuratObject(
    counts = chrom_assay2,
    assay = "peaks",
    project = "chicken_ATAC"
  )

  Annotation(obj1) <- annotation

  slotNames(obj1)
  if ("annotation" %in% slotNames(obj1)) {
    print(class(obj1@annotation))
    head(obj1@annotation)
  }

  head(obj1@meta.data)
}

if (.mode == "build") {
  obj1 <- RenameCells(obj1, new.names = paste0(
    colnames(obj1),
    "___sample_1_whole_telencephalon"
  ))

  obj1$sample <- "sample_1_whole_telencephalon"

  head(obj1@meta.data)

  obj2 <- CreateSeuratObject(
    counts = chrom_assay2,
    assay = "peaks",
    project = "chicken_ATAC"
  )

  obj2 <- RenameCells(obj2, new.names = paste0(
    colnames(obj2),
    "___sample_2_coronal_section"
  ))

  head(obj2@meta.data)

  class(obj2[["peaks"]])
  class(obj1[["peaks"]])

  Key(obj1[["peaks"]]) <- "S1ATAC_"
  Key(obj2[["peaks"]]) <- "S2ATAC_"

  lapply(obj1@assays, function(x) x@key)

  lapply(obj2@assays, function(x) x@key)

  obj <- merge(obj1, obj2, add.cell.ids = c("S1","S2"))

  head(obj@meta.data)

  if (.args[[3L]] == "hecker") {
    meta <- read.csv("/data/work/hecker/metadata.csv", row.names = 1)
  } else {
    meta <- read.csv("/data/work/scenic/metadata.csv", row.names = 1)
  }
  head(rownames(meta))

  rownames(meta) <- paste0(
    ifelse(grepl("sample_1", rownames(meta)), "S1_",
           ifelse(grepl("sample_2", rownames(meta)), "S2_", "")),
    rownames(meta)
  )

  if (!"celltype_new" %in% colnames(meta) || !any(rownames(meta) %in% colnames(obj))) {
    stop("Metadata must include celltype_new and matching barcodes.")
  }
  obj <- AddMetaData(obj, metadata = meta)

  head(obj@meta.data)

  target_types <- c("NSC", "aNSC", "IMNs", "NB")
  missing_types <- setdiff(target_types, unique(obj$celltype_new))
  if (length(missing_types) > 0) {
    warning("以下细胞类型不存在：", paste(missing_types, collapse = ", "))
  }
  atac_subset <- subset(obj, subset = celltype_new %in% target_types)
  cat("子集对象包含细胞数：", ncol(atac_subset), "\n")
  cat("子集中细胞类型分布：\n")
  print(table(atac_subset$celltype_new))

  atac_subset <- atac_subset[Matrix::rowSums(atac_subset) > 10, ]

  saveRDS(atac_subset, file = '/data/work/hecker/GSE262321_RAW/atac_subset.rds')
}

if (.mode %in% c("analysis", "dar", "pseudotime", "split", "qc", "remerge", "sample-qc", "fragments")) {
  atac_subset<- readRDS('/data/work/hecker/GSE262321_RAW/atac_subset.rds')
}

if (.mode %in% c("analysis", "dar", "pseudotime")) {
  .ensure_dir("/data/work/plot")
  if (!"peaks" %in% names(atac_subset@assays) || !"celltype_new" %in% colnames(atac_subset[[]])) {
    stop("atac_subset.rds must contain the peaks assay and celltype_new.")
  }
  DefaultAssay(atac_subset) <- "peaks"
  atac_subset <- RunTFIDF(atac_subset)
  atac_subset <- FindTopFeatures(atac_subset, min.cutoff = 'q0')
  atac_subset <- RunSVD(atac_subset)
  atac_subset <- FindNeighbors(atac_subset, reduction = 'lsi', dims = 2:20)
  atac_subset <- FindClusters(atac_subset, resolution = 0.3)
  atac_subset <- RunUMAP(atac_subset, reduction = 'lsi', dims = 2:20)

  cell_colors <- c(
  'aNSC' = '#F0635C',
  'NSC' = '#E7F4E2',
  'IMNs' = '#F0C889',
  'NB' = '#B5D9CD'
  )

  Idents(atac_subset) <- "celltype_new"
  p_atac <- DimPlot(object = atac_subset,
    pt.size = 1, label = TRUE,cols = cell_colors)
  ggsave("/data/work/plot/atac_subset_neurogenic.pdf", plot = p_atac, width =4.5, height = 4.8)
}

if (.mode %in% c("analysis", "dar")) {
  read_dar_peaks <- function(file_path) {
    df <- read.csv(
      file_path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    colnames(df) <- trimws(colnames(df))
    colnames(df)[is.na(colnames(df)) | colnames(df) == ""] <- "unnamed_col"
    colnames(df) <- make.unique(colnames(df))
    message("\nFile: ", basename(file_path))
    print(colnames(df))
    p_col <- intersect(
      c("p_val_adj", "p_val.adj", "padj", "p_adj", "p.adjust"),
      colnames(df)
    )
    fc_col <- intersect(
      c("avg_log2FC", "avg_logFC", "avg_log2_FC", "log2FC", "logFC"),
      colnames(df)
    )
    if (length(p_col) == 0) {
      stop("Cannot find adjusted P-value column in: ", file_path)
    }
    if (length(fc_col) == 0) {
      stop("Cannot find log2FC column in: ", file_path)
    }
    keep <- !is.na(df[[p_col[1]]]) &
      !is.na(df[[fc_col[1]]]) &
      df[[p_col[1]]] < 0.05 &
      df[[fc_col[1]]] > 0
    df_sig <- df[keep, , drop = FALSE]
    peak_col <- intersect(
      c("peak", "peaks", "feature", "features", "X", "unnamed_col"),
      colnames(df_sig)
    )
    if (length(peak_col) > 0) {
      peaks <- df_sig[[peak_col[1]]]
    } else {
      peaks <- df_sig[[1]]
    }
    peaks <- as.character(peaks)
    peaks <- peaks[!is.na(peaks) & peaks != ""]
    unique(peaks)
  }

  table(atac_subset$celltype_new, useNA = "ifany")
  unique(atac_subset$celltype_new)

  DefaultAssay(atac_subset) <- 'peaks'
  Idents(atac_subset) <- "celltype_new"
  da_peaks <- FindMarkers(
    object = atac_subset,
    logfc.threshold = 0.5,
    ident.1 = "NSC",
    ident.2 = c("IMNs", "aNSC", "NB"),
    latent.vars = c('nCount_peaks'),
    test.use = 'wilcox',
    min.pct = 0.05
  )
  head(da_peaks)

  write.csv(da_peaks, file = "/data/work/hecker/GSE262321_RAW/da_peaks_NSC.csv", row.names = TRUE)

  da_peaks2 <- FindMarkers(
    object = atac_subset,
    logfc.threshold = 0.5,
    ident.1 = "aNSC",
    ident.2 = c("IMNs", "NSC", "NB"),
    test.use = 'wilcox',
    min.pct = 0.05
  )
  head(da_peaks2)

  write.csv(da_peaks2, file = "/data/work/hecker/GSE262321_RAW/da_peaks_aNSC.csv", row.names = TRUE)

  da_peaks3 <- FindMarkers(
    object = atac_subset,
    logfc.threshold = 0.5,
    ident.1 = "NB",
    ident.2 = c("IMNs", "aNSC", "NSC"),
    test.use = 'wilcox',
    min.pct = 0.05
  )
  head(da_peaks3)

  write.csv(da_peaks3, file = "/data/work/hecker/GSE262321_RAW/da_peaks_NB.csv", row.names = TRUE)

  da_peaks4 <- FindMarkers(
    object = atac_subset,
    logfc.threshold = 0.5,
    ident.1 = "IMNs",
    ident.2 = c("NSC", "aNSC", "NB"),
    test.use = 'wilcox',
    min.pct = 0.05
  )
  head(da_peaks4)

  write.csv(da_peaks4, file = "/data/work/hecker/GSE262321_RAW/da_peaks_IMNs.csv", row.names = TRUE)

  library(Seurat)
  library(dplyr)
  library(pheatmap)
  peak_assay <- "peaks"
  DefaultAssay(atac_subset) <- peak_assay
  dar_files <- c(
    NSC  = "/data/work/hecker/GSE262321_RAW/da_peaks_NSC.csv",
    aNSC = "/data/work/hecker/GSE262321_RAW/da_peaks_aNSC.csv",
    NB   = "/data/work/hecker/GSE262321_RAW/da_peaks_NB.csv",
    IMNs = "/data/work/hecker/GSE262321_RAW/da_peaks_IMNs.csv"
  )
  dar_peaks_list <- lapply(dar_files, read_dar_peaks)
  print(sapply(dar_peaks_list, length))
  dar_peaks <- unique(unlist(dar_peaks_list))
  dar_peaks <- intersect(dar_peaks, rownames(atac_subset))
  length(dar_peaks)
  dar_peaks_list <- lapply(dar_files, read_dar_peaks)
  print(sapply(dar_peaks_list, length))
  dar_peaks <- unique(unlist(dar_peaks_list))
  length(dar_peaks)
  dar_peaks <- intersect(dar_peaks, rownames(atac_subset))
  length(dar_peaks)
  head(dar_peaks)
  head(rownames(atac_subset))
  celltype_order <- c("IMNs","NSC", "aNSC", "NB" )
  atac_subset$celltype_new <- factor(
    atac_subset$celltype_new,
    levels = celltype_order
  )
  avg_dar <- AverageExpression(
    atac_subset,
    assays = peak_assay,
    features = dar_peaks,
    group.by = "celltype_new",
    layer = "data",
    verbose = FALSE
  )[[peak_assay]]
  avg_dar <- avg_dar[, celltype_order, drop = FALSE]
  avg_dar_z <- t(scale(t(as.matrix(avg_dar))))
  avg_dar_z <- avg_dar_z[
    apply(avg_dar_z, 1, function(x) all(is.finite(x))),
    ,
    drop = FALSE
  ]
  print(dim(avg_dar_z))

  pheatmap(
    avg_dar_z,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    show_rownames = FALSE,
    fontsize_col = 12,
       color = colorRampPalette( c("#aaa1ce", "white", "#ffa631"))(100),
    main = "Differentially accessible peaks across cell types"
  )

  pheatmap(
    avg_dar_z,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    show_rownames = FALSE,
    fontsize_col = 12,
       width = 5,
      height = 8,
       filename = "/data/work/plot/heatmap_DAR_10k_peaks.pdf",
    main = "Differentially accessible peaks across cell types"
  )
}

if (.mode %in% c("analysis", "pseudotime")) {
  new_cell_names <- gsub("^S[12]_", "", colnames(atac_subset))
  atac_subset <- RenameCells(atac_subset, new.names = new_cell_names)
  head(colnames(atac_subset))

  pt_df <- read.csv(
    "/data/work/scenic/hecker/cds_pseudotime.csv",
    stringsAsFactors = FALSE
  )
  head(pt_df)
  colnames(pt_df)
  rownames(pt_df) <- pt_df$cell_id
  atac_subset$pseudotime <- pt_df[colnames(atac_subset), "pseudotime"]
  print(table(is.na(atac_subset$pseudotime)))
  head(atac_subset@meta.data)

  library(viridis)
  p <- FeaturePlot(
    atac_subset,
    features = "pseudotime",
    reduction = "umap",
    pt.size = 1,
    order = TRUE
  ) +
    scale_color_viridis_c(
      option = "plasma",
      direction = 1,
      na.value = "grey85",
      name = "pseudotime"
    )
  p
  ggsave("/data/work/plot/atac_subset_neurogenic_pseudotime.pdf", plot = p, width =5, height = 5)
}

if (.mode %in% c("split", "qc", "fragments")) {
  obj_list <- SplitObject(atac_subset, split.by = "sample_name")

  obj2 <- obj_list[["sample_2_coronal_section"]]
  obj2 <- RenameCells(
    obj2,
    new.names = sub("^S2_|___sample_2_coronal_section$", "", colnames(obj2))
  )

  obj2 <- RenameCells(
    obj2,
    new.names = sub("^S2_|___sample_2_coronal_section$", "", colnames(obj2))
  )

  meta <- obj2@meta.data

  if (.mode == "split") write.csv(meta, "metadata_sample_2_coronal_section.csv")

  obj1metadata <- obj_list[["sample_1_whole_telencephalon"]]
  obj2metadata <- obj_list[["sample_2_coronal_section"]]
  obj1 <- obj1metadata
  obj1 <- RenameCells(
    obj1,
    new.names = sub("^S1_|___sample_1_whole_telencephalon$", "", colnames(obj1))
  )
  meta <- obj1@meta.data

  head(obj1@meta.data)

  obj1 <- RenameCells(
    obj1,
    new.names = sub("^S1_|___sample_1_whole_telencephalon$", "", colnames(obj1))
  )

  Fragments(obj1)

  Annotation(obj1)

  meta <- obj1@meta.data
}

if (.mode == "fragments") {
  frag_obj <- Fragments(obj1)
  frag_obj

  frag_file <- frag_obj[[1]]@path
  frag_file

  frag_obj <- Fragments(obj1)
  frag_file <- frag_obj[[1]]@path
  frag_file

  library(data.table)
  frag_df <- fread(frag_file, header = FALSE)

  Fragments(atac_subset)

  head(colnames(atac_subset))

  frag_file <- "/data/work/hecker/GSE262321_RAW/GSM8163335_sample_1_whole_telencephalon_atac_fragments.tsv.gz"
  system(paste("zcat", frag_file, "| head"))
}

if (.mode == "qc") {
  obj1 <- TSSEnrichment(obj1)

  obj1 <- NucleosomeSignal(obj1)

  obj1$nucleosome_group <- ifelse(obj1$nucleosome_signal > 4, 'NS > 4', 'NS < 4')

  atac_subset <- TSSEnrichment(atac_subset)
}

if (.mode %in% c("remerge", "sample-qc")) {
  new_cell_names <- gsub("^S[12]_", "", colnames(atac_subset))
  atac_subset <- RenameCells(atac_subset, new.names = new_cell_names)
  head(colnames(atac_subset))

  obj_list <- SplitObject(atac_subset, split.by = "sample_name")

  obj1metadata <- obj_list[["sample_1_whole_telencephalon"]]
  obj2metadata <- obj_list[["sample_2_coronal_section"]]

  obj1metadata <- RenameCells(
    obj1metadata,
    new.names = sub("^S1_|___sample_1_whole_telencephalon$", "", colnames(obj1metadata))
  )

  head(obj1metadata@meta.data)

  meta1 <- obj1metadata@meta.data

  obj2metadata <- RenameCells(
    obj2metadata,
    new.names = sub("^S2_|___sample_2_coronal_section$", "", colnames(obj2metadata))
  )

  head(obj2metadata@meta.data)

  meta2 <- obj2metadata@meta.data
}

if (.mode == "remerge") {
  common_cells <- intersect(rownames(meta1), colnames(obj1))
  obj1_new <- subset(obj1, cells = common_cells)

  obj1_new@meta.data <- meta1[common_cells, ]
  obj1_new

  obj1_new@meta.data

  common_cells <- intersect(rownames(meta2), colnames(obj2))
  obj2_new <- subset(obj2, cells = common_cells)

  obj2_new@meta.data <- meta2[common_cells, ]
  obj2_new

  obj2_new@meta.data

  obj <- merge(obj1_new, obj2_new, add.cell.ids = c("S1","S2"))

  obj@meta.data

  warning("Original exploratory branch filters obj1 with row sums from the merged object. This branch does not feed analysis.")
  obj <- obj1[Matrix::rowSums(obj) > 10, ]

  atac_subset <- obj

  atac_subset <- RunTFIDF(atac_subset)
  atac_subset <- FindTopFeatures(atac_subset, min.cutoff = 'q0')
  atac_subset <- RunSVD(atac_subset)
  atac_subset <- FindNeighbors(atac_subset, reduction = 'lsi', dims = 2:20)
  atac_subset <- FindClusters(atac_subset, resolution = 0.3)
  atac_subset <- RunUMAP(atac_subset, reduction = 'lsi', dims = 2:20)

  head(atac_subset@meta.data)

  if ("celltype_new" %in% colnames(atac_subset[[]])) {
    Idents(atac_subset) <- "celltype_new"
    print(DimPlot(object = atac_subset, label = TRUE))
  }

  head(unique(annotation$gene_name), 20)
  length(unique(annotation$gene_name))

  obj1_new <- Annotation(obj1_new, annotation = annotation)

  slotNames(obj1_new)
  if ("annotation" %in% slotNames(obj1_new)) {
    print(class(obj1_new@annotation))
    head(obj1_new@annotation)
  }
}

if (.mode == "coverage") {
  warning("Exploratory coverage call. The original regional plot failed and its annotation and mode arguments are version-dependent.")
  print(CoveragePlot(
    object = obj1,
    region = GRanges("chr18", IRanges(8785944, 8791001)),
    annotation = annotation,
    extend.upstream = 100,
       mode = "coverage",
    extend.downstream = 100,
    ncol = 1
  ))
}

if (.mode == "sample-qc") {
  obj1 <- obj1[Matrix::rowSums(obj1) > 10, ]

  head(seqlevels(obj1))
  head(seqlevels(annotation))

  obj1 <- TSSEnrichment(obj1)

  head(obj1[[]])

  chrom_assay1

  obj1 <- CreateSeuratObject(
    counts = chrom_assay1,
    assay = "peaks",
    project = "chicken_ATAC"
  )

  meta <- meta1
  common_cells <- intersect(rownames(meta), colnames(obj1))
  obj1_new <- subset(obj1, cells = common_cells)

  obj1_new@meta.data <- meta[common_cells, ]
  obj1_new

  obj1_new <- obj1_new[Matrix::rowSums(obj1_new) > 10, ]

  obj1_new <- TSSEnrichment(obj1_new)

  frag_file <- Fragments(obj1_new)[[1]]@path
  frag_df <- read.table(gzfile(frag_file), header = FALSE)
  cells_obj <- colnames(obj1_new)
  frag_cells <- unique(frag_df[,4])
  length(intersect(cells_obj, frag_cells))

  meta <- obj1_new@meta.data
  write.csv(meta, "metadata.csv")
}

if (.mode == "alternative") {
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  atac_obj <- readRDS("/data/input/Files/data_transfer/shanhongcheng/shanhongcheng/atac_seurat_v1.rds")
  cat("原始数据中的细胞类型: ", paste(unique(atac_obj$celltype_new), collapse = ", "), "\n")
  if (is.null(atac_obj[["peaks"]]@fragments)) {
    warning("未找到 fragments 文件路径！请手动设置：\n",
            "  atac_obj[['peaks']]@fragments <- 'path/to/fragments.tsv.gz'")
  }

  head(atac_obj@meta.data)

  atac_obj

  atac_obj <- NucleosomeSignal(atac_obj)
  if (!is.null(atac_obj[["peaks"]]@fragments)) {
    atac_obj <- TSSEnrichment(atac_obj, fast = TRUE)
  } else {
    cat("跳过 TSS enrichment 计算，因为缺少 fragments 文件。\n")
  }
  qc_plot1 <- VlnPlot(atac_obj,
                      features = c("nCount_peaks", "nFeature_peaks", "nucleosome_signal"),
                      ncol = 3, pt.size = 0)
  if ("TSS.enrichment" %in% colnames(atac_obj@meta.data)) {
    qc_plot2 <- VlnPlot(atac_obj, features = "TSS.enrichment", pt.size = 0)
    print(qc_plot1 + qc_plot2)
  } else {
    print(qc_plot1)
  }
  atac_obj <- RunTFIDF(atac_obj)
  atac_obj <- FindTopFeatures(atac_obj, min.cutoff = 'q0')
  atac_obj <- RunSVD(atac_obj)
  DepthCor(atac_obj)
  atac_obj <- FindNeighbors(atac_obj, reduction = 'lsi', dims = 2:30)
  atac_obj <- FindClusters(atac_obj, resolution = 0.5)
  atac_obj <- RunUMAP(atac_obj, reduction = 'lsi', dims = 2:30)
  umap_original <- DimPlot(atac_obj, group.by = "celltype_new", label = TRUE) + ggtitle("Original cell types")
  umap_cluster <- DimPlot(atac_obj, group.by = "seurat_clusters", label = TRUE) + ggtitle("Signac clusters")
  print(umap_original + umap_cluster)
  target_types <- c("NSC", "aNSC", "IMNs", "NB")
  missing_types <- setdiff(target_types, unique(atac_obj$celltype_new))
  if (length(missing_types) > 0) {
    warning("以下细胞类型不存在：", paste(missing_types, collapse = ", "))
  }
  atac_subset <- subset(atac_obj, subset = celltype_new %in% target_types)
  cat("子集对象包含细胞数：", ncol(atac_subset), "\n")
  cat("子集中细胞类型分布：\n")
  print(table(atac_subset$celltype_new))
  DefaultAssay(atac_subset) <- "peaks"
  atac_subset <- RunTFIDF(atac_subset)
  atac_subset <- FindTopFeatures(atac_subset, min.cutoff = 'q0')
  atac_subset <- RunSVD(atac_subset)
  atac_subset <- FindNeighbors(atac_subset, reduction = 'lsi', dims = 2:20)
  atac_subset <- FindClusters(atac_subset, resolution = 0.3)
  atac_subset <- RunUMAP(atac_subset, reduction = 'lsi', dims = 2:20)
  p_sub <- DimPlot(atac_subset, group.by = "celltype_new", label = TRUE) +
           ggtitle("Subset: NSC, aNSC, IMNs, NB")
  print(p_sub)
  saveRDS(atac_subset, file = "atac_subset_NSC_aNSC_IMNs_NB.rds")
  cat("子集对象已保存为 atac_subset_NSC_aNSC_IMNs_NB.rds\n")
  ggsave("UMAP_original_subset.png", plot = p_sub, width = 8, height = 6)
}
