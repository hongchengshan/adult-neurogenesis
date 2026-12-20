#!/usr/bin/env Rscript

.libPaths(c("/public/work/Personal/wangkailai/Software/Anaconda/envs/scRNA/lib/R/library"))

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(ggplot2)
  library(GenomicRanges)
})

args = commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/03_coverageplot.R FOXP2 [PRDM16 ...]", call. = FALSE)
}

workdir = "/public/work/Personal/yiyaoran/44.coverage_plot"
object_file = paste0(workdir, "/objects/GSE262321_signac_atac.rds")
out_dir = paste0(workdir, "/results/coverageplot")

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

obj = readRDS(object_file)
DefaultAssay(obj) = "ATAC"

annotation = Annotation(obj[["ATAC"]])
if (is.null(annotation) || length(annotation) == 0) {
  stop("ATAC assay has no gene annotation.", call. = FALSE)
}

if (!"gene_name" %in% colnames(mcols(annotation))) {
  stop("Annotation does not contain gene_name.", call. = FALSE)
}

annotation$tx_id = annotation$transcript_id
Annotation(obj[["ATAC"]]) = annotation

for (gene in args) {
  gene_name_vec = as.character(annotation$gene_name)
  type_vec = as.character(annotation$type)
  matches = annotation[!is.na(gene_name_vec) & !is.na(type_vec) & gene_name_vec == gene & type_vec == "gene"]

  if (length(matches) == 0) {
    stop("Gene not found in annotation: ", gene, call. = FALSE)
  }

  gene_record = matches[1]
  gene_chr = as.character(seqnames(gene_record))
  gene_strand = as.character(strand(gene_record))

  if (gene_strand == "+") {
    tss_pos = start(gene_record)
  } else if (gene_strand == "-") {
    tss_pos = end(gene_record)
  } else {
    stop("Gene strand is not + or -: ", gene, call. = FALSE)
  }

  region_start = tss_pos - 10000
  if (region_start < 1) {
    region_start = 1
  }
  region_end = tss_pos + 10000
  region_use = GRanges(
    seqnames = gene_chr,
    ranges = IRanges(start = region_start, end = region_end)
  )

  message("Plotting ", gene)

  p = CoveragePlot(
    object = obj,
    region = region_use,
    assay = "ATAC",
    group.by = "celltype",
    annotation = TRUE,
    peaks = TRUE
  )

  safe_gene = gsub("[^A-Za-z0-9_.-]+", "_", gene)
  pdf_file = paste0(out_dir, "/", safe_gene, "_celltype_TSS_10kb.pdf")
  png_file = paste0(out_dir, "/", safe_gene, "_celltype_TSS_10kb.png")

  ggsave(pdf_file, plot = p, width = 12, height = 8, units = "in", limitsize = FALSE)
  ggsave(png_file, plot = p, width = 12, height = 8, units = "in", dpi = 300, limitsize = FALSE)
}
