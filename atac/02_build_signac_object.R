#!/usr/bin/env Rscript

.libPaths(c("/public/work/Personal/wangkailai/Software/Anaconda/envs/scRNA/lib/R/library"))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(rtracklayer)
})

workdir = "/public/work/Personal/yiyaoran/44.coverage_plot"
raw_dir = paste0(workdir, "/data/raw")
ref_dir = paste0(workdir, "/data/ref")
processed_dir = paste0(workdir, "/data/processed")
objects_dir = paste0(workdir, "/objects")

barcodes_file = paste0(raw_dir, "/GSE262321_atac_barcodes.tsv.gz")
features_file = paste0(raw_dir, "/GSE262321_atac_features.tsv.gz")
matrix_file = paste0(raw_dir, "/GSE262321_atac_counts_matrix.mtx.gz")
metadata_file = paste0(raw_dir, "/GSE262321_meta_data.tsv.gz")
gtf_file = paste0(ref_dir, "/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf.gz")
fragment_sample1 = paste0(processed_dir, "/sample_1.fragments.tsv.gz")
fragment_sample2 = paste0(processed_dir, "/sample_2.fragments.tsv.gz")
out_file = paste0(objects_dir, "/GSE262321_signac_atac.rds")

if (!dir.exists(objects_dir)) {
  dir.create(objects_dir, recursive = TRUE)
}

required_files = c(
  barcodes_file,
  features_file,
  matrix_file,
  metadata_file,
  gtf_file,
  fragment_sample1,
  paste0(fragment_sample1, ".tbi"),
  fragment_sample2,
  paste0(fragment_sample2, ".tbi")
)

missing_files = required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing ATAC input files:\n", paste(missing_files, collapse = "\n"), call. = FALSE)
}
matrix_connection = gzfile(matrix_file, "rt")
counts = tryCatch(readMM(matrix_connection), finally = close(matrix_connection))
features = read.delim(features_file, header = FALSE, stringsAsFactors = FALSE)
barcodes = read.delim(barcodes_file, header = FALSE, stringsAsFactors = FALSE)

if (nrow(features) != nrow(counts)) {
  stop("Feature number does not match matrix rows.", call. = FALSE)
}

if (nrow(barcodes) != ncol(counts)) {
  stop("Barcode number does not match matrix columns.", call. = FALSE)
}

peak_strings = features[[1]]
peak_parts = do.call(rbind, strsplit(peak_strings, "[:-]"))

peak_ranges = GRanges(
  seqnames = peak_parts[, 1],
  ranges = IRanges(start = as.integer(peak_parts[, 2]), end = as.integer(peak_parts[, 3]))
)

rownames(counts) = peak_strings
colnames(counts) = barcodes[[1]]

metadata = read.delim(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("cell_id", "celltype") %in% colnames(metadata))) {
  stop("ATAC metadata must contain cell_id and celltype.", call. = FALSE)
}
if (anyDuplicated(metadata$cell_id)) stop("ATAC metadata contains duplicate cell_id values.", call. = FALSE)
rownames(metadata) = metadata$cell_id

common_cells = intersect(colnames(counts), rownames(metadata))
if (length(common_cells) == 0) {
  stop("No overlapping cells between ATAC matrix and metadata.", call. = FALSE)
}

counts = counts[, common_cells, drop = FALSE]
metadata = metadata[common_cells, , drop = FALSE]

annotation = import(gtf_file)
gene_records = annotation[annotation$type == "gene"]

if (!"gene_name" %in% colnames(mcols(gene_records))) {
  stop("GTF gene records do not contain gene_name.", call. = FALSE)
}

gene_idx = which(annotation$type == "gene")
annotation$gene_name[gene_idx] = gene_records$gene_name
annotation$tx_id = annotation$transcript_id

seqlevels(annotation) = ifelse(grepl("^chr", seqlevels(annotation)),
                               seqlevels(annotation),
                               paste0("chr", seqlevels(annotation)))
genome(annotation) = "galGal6"

sample1_cells = colnames(counts)[grepl("___sample_1_whole_telencephalon$", colnames(counts))]
sample2_cells = colnames(counts)[grepl("___sample_2_coronal_section$", colnames(counts))]

cell_map_sample1 = sub("___sample_1_whole_telencephalon$", "", sample1_cells)
names(cell_map_sample1) = sample1_cells

cell_map_sample2 = sub("___sample_2_coronal_section$", "", sample2_cells)
names(cell_map_sample2) = sample2_cells

fragments = list(
  CreateFragmentObject(path = fragment_sample1, cells = cell_map_sample1, validate.fragments = TRUE),
  CreateFragmentObject(path = fragment_sample2, cells = cell_map_sample2, validate.fragments = TRUE)
)

chrom_assay = CreateChromatinAssay(
  counts = counts,
  ranges = peak_ranges,
  sep = c(":", "-"),
  genome = "galGal6",
  fragments = fragments,
  annotation = annotation,
  validate.fragments = TRUE
)

obj = CreateSeuratObject(
  counts = chrom_assay,
  assay = "ATAC",
  meta.data = metadata
)

DefaultAssay(obj) = "ATAC"
Idents(obj) = obj$celltype

saveRDS(obj, out_file)
