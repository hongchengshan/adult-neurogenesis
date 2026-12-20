#!/usr/bin/env Rscript

.script_file <- local({
  sourced <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  if (length(sourced)) return(normalizePath(tail(sourced, 1)[[1]]))
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(arg)) stop("Run with Rscript or source this file by path.", call. = FALSE)
  normalizePath(sub("^--file=", "", arg[[1]]))
})
source(file.path(dirname(.script_file), "trajectory_runtime.R"))

library(CytoTRACE2)

library("Seurat")

ensure_output_parent("/data/work/cytotrace2/Tel_Glu_dev_cytotrace2_result.csv")
Tel_Glu <- readRDS('/data/work/hdWGCNA/combined_neurogenesis_three_species.rds')
Idents(Tel_Glu) <- Tel_Glu$`celltype_final`
result_sce <- cytotrace2(Tel_Glu,
                    is_seurat = TRUE,
                    slot_type = "counts",
                    species = "human",
                    seed = 1234)

annotation <- data.frame(phenotype = result_sce@meta.data$celltype_final, row.names = colnames(result_sce))
CytoTRACE2_Score <- as.data.frame(result_sce$CytoTRACE2_Score)
rownames(CytoTRACE2_Score) <- colnames(result_sce)
write.csv(CytoTRACE2_Score, file = "/data/work/cytotrace2/Tel_Glu_dev_cytotrace2_result.csv")
CytoTRACE2_Potency <- as.data.frame(result_sce$CytoTRACE2_Potency)
rownames(CytoTRACE2_Potency) <- colnames(result_sce)
CytoTRACE2_Relative <- as.data.frame(result_sce$CytoTRACE2_Relative)
rownames(CytoTRACE2_Relative) <- colnames(result_sce)
preKNN_CytoTRACE2_Score <- as.data.frame(result_sce$preKNN_CytoTRACE2_Score)
rownames(preKNN_CytoTRACE2_Score) <- colnames(result_sce)
preKNN_CytoTRACE2_Potency <- as.data.frame(result_sce$preKNN_CytoTRACE2_Potency)
rownames(preKNN_CytoTRACE2_Potency) <- colnames(result_sce)
write.csv(CytoTRACE2_Potency, file = "/data/work/cytotrace2/Tel_Glu_dev_CytoTRACE2_Potency.csv")
write.csv(CytoTRACE2_Relative, file = "/data/work/cytotrace2/Tel_Glu_dev_CytoTRACE2_Relative.csv")
write.csv(preKNN_CytoTRACE2_Score, file = "/data/work/cytotrace2/Tel_Glu_dev_preKNN_CytoTRACE2_Score.csv")
write.csv(preKNN_CytoTRACE2_Potency, file = "/data/work/cytotrace2/Tel_Glu_dev_preKNN_CytoTRACE2_Potency.csv")
