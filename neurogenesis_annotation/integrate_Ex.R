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

chick_brain_obj <- readRDS('/data/work/combined_ex.rds')

zf_ex_obj <- readRDS('/data/work/zf_ex_obj.rds')

zf_ex_obj$individual <- NA
zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF1_L_CTX"] <- "ZF1"
zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF1_L_duanyu"] <- "ZF1"
zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF1_NCL"] <- "ZF1"

zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF2_L_CTX"] <- "ZF2"
zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF2_L_duanyu"] <- "ZF2"
zf_ex_obj$individual[zf_ex_obj$sampleName == "ZF2_NCL"] <- "ZF2"

pica_serica_ex_obj <- .magpie_metadata(readRDS(.magpie_input('/data/work/pica_serica_ex_obj.rds')))

pica_serica_ex_obj$individual <- NA
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "LDVR"] <- "pica_adult"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "LHp"] <- "pica_adult"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "Lwulst"] <- "pica_adult"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "RDVR"] <- "pica_adult"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "RHp"] <- "pica_adult"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "RWulst"] <- "pica_adult"

pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "yaDVR"] <- "pica_juvenile"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "yaHp"] <- "pica_juvenile"
pica_serica_ex_obj$individual[pica_serica_ex_obj$sample == "yaWulst"] <- "pica_juvenile"

DefaultAssay(zf_ex_obj) <- "RNA"
DefaultAssay(chick_brain_obj) <- "RNA"
DefaultAssay(pica_serica_ex_obj) <- "RNA"

for (.input_obj in list(chick_brain_obj, pica_serica_ex_obj, zf_ex_obj)) {
  if (!"individual" %in% colnames(.input_obj[[]])) stop("Missing individual metadata.")
  if (anyNA(.input_obj$individual)) warning("Missing individual IDs before SplitObject. Review the original sample names.")
}

obj_list <- c(
  SplitObject(chick_brain_obj, split.by = "individual"),
  SplitObject(pica_serica_ex_obj, split.by = "individual"),
  SplitObject(zf_ex_obj, split.by = "individual")
)

obj_list
if (anyDuplicated(names(obj_list))) warning("Repeated individual IDs. Check the original input objects.")
if (any(c("PG1", "PG2") %in% names(obj_list))) {
  warning("PG1 or PG2 is present. Confirm its provenance. The original code does not exclude these IDs.")
}

obj_list <- lapply(obj_list, function(x) {
  if ("SCT" %in% Assays(x)) {
    x[["SCT"]] <- NULL
  }
  DefaultAssay(x) <- "RNA"
  x
})

for (nm in names(obj_list)) {
  DefaultAssay(obj_list[[nm]]) <- "RNA"

  obj_list[[nm]]$species <- nm

  obj_list[[nm]] <- RenameCells(obj_list[[nm]], add.cell.id = nm)

  if (anyDuplicated(rownames(obj_list[[nm]]))) {
    rownames(obj_list[[nm]]) <- make.unique(rownames(obj_list[[nm]]))
  }
}

common_genes <- Reduce(intersect, lapply(obj_list, rownames))
length(common_genes)

obj_list <- lapply(obj_list, function(x) {
  subset(x, features = common_genes)
})

obj_list <- lapply(obj_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  x
})

features <- SelectIntegrationFeatures(
  object.list = obj_list,
  nfeatures = 3000
)

obj_list <- lapply(obj_list, function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x
})

anchors <- FindIntegrationAnchors(
  object.list = obj_list,
  anchor.features = features,
  reduction = "cca",
  dims = 1:30
)

combined_ex <- IntegrateData(
  anchorset = anchors,
  normalization.method = "LogNormalize"
)

variable_feature <- rownames(combined_ex)
combined_ex <- ScaleData(combined_ex, features = variable_feature,  vars.to.regress = c("nCount_RNA"))
DefaultAssay(combined_ex) <- "integrated"
combined_ex <- RunPCA(combined_ex, npcs = 30, verbose = FALSE)
combined_ex <- RunUMAP(combined_ex, dims = 1:30)
combined_ex <- FindNeighbors(combined_ex, dims = 1:30)
warning("Original argument resexution = 0.5 may be ignored or rejected. Confirm the effective clustering setting in the saved object.")
combined_ex <- FindClusters(combined_ex, resexution = 0.5)

saveRDS(combined_ex, file = "/data/work/three_species_ex_obj_individual.rds")
