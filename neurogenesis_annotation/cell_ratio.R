#!/usr/bin/env Rscript

for (output_dir in c("/data/work/plot", "/data/work/hecker")) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

library("Seurat")
library("tidyverse")
library("cowplot")
library("patchwork")

pica_serica <- readRDS('/data/work/hecker/pica_reanno.rds')

hecker <- readRDS('/data/work/hecker/hecker_reanno.rds')

bassi <- readRDS('/data/work/hecker/bassi_reanno.rds')

zebrafinch <- readRDS('/data/work/hecker/zebrafinch_reanno.rds')

colnames(pica_serica@meta.data)

table(pica_serica$sample)

table(pica_serica$stage)

colnames(hecker@meta.data)

table(hecker$sample_name)

colnames(bassi@meta.data)

table(bassi$sample)

table(bassi$library)

table(bassi$dissection)

table(bassi$library, bassi$dissection, useNA = "ifany")

table(bassi$individual)

colnames(zebrafinch@meta.data)

table(zebrafinch$library)

table(zebrafinch$library, zebrafinch$sampleName, useNA = "ifany")

Idents(hecker) <- "celltype_new"
table(Idents(hecker), hecker$sample_name)
Cellratio_hecker <- prop.table(table(Idents(hecker), hecker$sample_name), margin = 2)
Cellratio_hecker <- as.data.frame(Cellratio_hecker)
colnames(Cellratio_hecker) <- c("celltype","sample","ratio")

Idents(bassi) <- "celltype_new"
table(Idents(bassi), bassi$sample)
Cellratio_bassi <- prop.table(table(Idents(bassi), bassi$sample), margin = 2)
Cellratio_bassi <- as.data.frame(Cellratio_bassi)
colnames(Cellratio_bassi) <- c("celltype","sample","ratio")

Idents(pica_serica) <- "celltype_new"
table(Idents(pica_serica), pica_serica$sample)
Cellratio_pica <- prop.table(table(Idents(pica_serica), pica_serica$sample), margin = 2)
Cellratio_pica <- as.data.frame(Cellratio_pica)
colnames(Cellratio_pica) <- c("celltype","sample","ratio")

Idents(zebrafinch) <- "celltype_new"
table(Idents(zebrafinch), zebrafinch$library)
Cellratio_zebrafinch <- prop.table(table(Idents(zebrafinch), zebrafinch$library), margin = 2)
Cellratio_zebrafinch <- as.data.frame(Cellratio_zebrafinch)
colnames(Cellratio_zebrafinch) <- c("celltype","sample","ratio")

library("Seurat")
library("tidyverse")
library("cowplot")
library("patchwork")

library(ggalluvial)

celltype_order <- c("aNSC", "Astro/ependymal", "Excitatory", "IMNs", "Inh_CGE_like", "Inh_LGE_like", "Inh_MGE_like", "IOL", "MGL", "NB", "NSC", "OL", "OPC", "Others")

cell_colors <- c(
'Astro/ependymal' = '#FF6B95',
'Excitatory' = '#e1a4c6',
'Inh_CGE_like' = '#B2E5FB',
'Inh_LGE_like' = '#F6C418',
'Inh_MGE_like' = '#c7deef',
'IOL' = '#E45A5F',
'MGL' = '#edeaa4',
'OL' = '#F19294',
'OPC' = '#684797',
'aNSC' = '#F0635C',
'NSC' = '#E7F4E2',
'IMNs' = '#F0C889',
'NB' = '#B5D9CD',
'Others' = '#C6E25C'
)

Cellratio_hecker$celltype <- as.factor(Cellratio_hecker$celltype)
Cellratio_hecker$celltype <- factor(Cellratio_hecker$celltype, levels = celltype_order)
cellratio_plot_hecker <- ggplot(Cellratio_hecker, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.1, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
print(cellratio_plot_hecker)
ggsave("/data/work/plot/hecker_library_cell_type_ratio.pdf", plot = cellratio_plot_hecker, width = 3.3, height = 4)

Cellratio_bassi$celltype <- as.factor(Cellratio_bassi$celltype)
Cellratio_bassi$celltype <- factor(Cellratio_bassi$celltype, levels = celltype_order)
cellratio_plot_bassi <- ggplot(Cellratio_bassi, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.1, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
print(cellratio_plot_bassi)
ggsave("/data/work/plot/bassi_library_cell_type_ratio.pdf", plot = cellratio_plot_bassi, width = 9, height = 4)

Cellratio_zebrafinch$celltype <- as.factor(Cellratio_zebrafinch$celltype)
Cellratio_zebrafinch$celltype <- factor(Cellratio_zebrafinch$celltype, levels = celltype_order)
cellratio_plot_zebrafinch <- ggplot(Cellratio_zebrafinch, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.1, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
print(cellratio_plot_zebrafinch)
ggsave("/data/work/plot/zf_library_cell_type_ratio.pdf", plot = cellratio_plot_zebrafinch, width = 10, height = 4)

Cellratio_pica$celltype <- as.factor(Cellratio_pica$celltype)
Cellratio_pica$celltype <- factor(Cellratio_pica$celltype, levels = celltype_order)

cellratio_plot_pica <- ggplot(Cellratio_pica, aes(x = sample, y = ratio, fill = celltype, stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.1, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()
print(cellratio_plot_pica)
ggsave("/data/work/plot/pica_library_cell_type_ratio.pdf", plot = cellratio_plot_pica, width = 6, height = 4)

table(zebrafinch$sampleName)

colnames(bassi@meta.data)

juvenile <- subset(pica_serica, subset = stage == "Juvenile")
adult    <- subset(pica_serica, subset = stage == "Adult")

obj_list <- list(
  hecker = hecker,
  bassi = bassi,
  zebrafinch = zebrafinch,
  adult = adult,
  juvenile = juvenile
)

library(dplyr)
library(purrr)

combined <- map(names(obj_list), function(name) {
  obj <- obj_list[[name]]
  Idents(obj) <- "celltype_new"
  tibble(cell = names(Idents(obj)), !!name := as.character(Idents(obj)))
}) %>%
  reduce(full_join, by = "cell") %>%
  column_to_rownames("cell")

library(tidyr)
library(dplyr)
library(ggplot2)
library(ggalluvial)

combined_long <- combined %>%
  rownames_to_column(var = "cell") %>%
  pivot_longer(cols = -cell, names_to = "sample", values_to = "celltype") %>%
  drop_na(celltype)

counts <- combined_long %>%
  group_by(sample, celltype) %>%
  summarise(n = n(), .groups = "drop")

total_per_sample <- counts %>%
  group_by(sample) %>%
  summarise(total = sum(n), .groups = "drop")

Cellratio <- counts %>%
  left_join(total_per_sample, by = "sample") %>%
  mutate(ratio = n / total) %>%
  select(celltype, sample, ratio)

sample_order <- c("hecker", "bassi", "zebrafinch", "adult", "juvenile")
Cellratio$sample <- factor(Cellratio$sample, levels = sample_order)

Cellratio$celltype <- as.factor(Cellratio$celltype)

cellratio_plot_combined <- ggplot(Cellratio, aes(x = sample, y = ratio, fill = celltype,
                      stratum = celltype, alluvium = celltype)) +
  geom_col(width = 0.7, color = NA) +
  geom_flow(stat = "alluvium", width = 0.7, alpha = 0.2, knot.pos = 0) +
  scale_fill_manual(values = cell_colors) +
  theme_classic()

print(cellratio_plot_combined)
ggsave("/data/work/hecker/pica_stage_cell_type_ratio.pdf", plot = cellratio_plot_combined, width = 5, height = 5)
