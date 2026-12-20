#!/usr/bin/env Rscript

.args <- commandArgs(trailingOnly = TRUE)
.mode <- if (length(.args)) .args[[1L]] else "combined"
.modes <- c("combined", "preview", "help")
if (!.mode %in% .modes) {
  stop("Choose one mode: ", paste(.modes, collapse = ", "), call. = FALSE)
}
if (identical(.mode, "help")) {
  cat(paste(.modes, collapse = " | "), "\n")
  quit(status = 0)
}

.script_dir <- local({
  paths <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
  args <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(paths)) dirname(normalizePath(tail(paths, 1)[[1]])) else if (length(args)) {
    dirname(normalizePath(sub("^--file=", "", args[[1]])))
  } else getwd()
})

.input <- function(path) {
  if (!file.exists(path)) {
    local_file <- file.path(.script_dir, basename(path))
    if (!file.exists(local_file)) stop("Missing input: ", path, " or ", local_file, call. = FALSE)
    path <- local_file
  }
  message("Input: ", path)
  path
}

.output <- function(path) {
  folder <- dirname(path)
  if (!dir.exists(dirname(folder)) || file.access(dirname(folder), 2) != 0L) {
    if (!dir.exists(folder) || file.access(folder, 2) != 0L) folder <- file.path(.script_dir, "plot")
  }
  if (dir.exists(folder) && file.access(folder, 2) != 0L) folder <- file.path(.script_dir, "plot")
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
  path <- file.path(folder, basename(path))
  message("Output: ", path)
  path
}

library(ggplot2)
library(dplyr)
library(data.table)
score_df_with_meta <- fread(
  .input("/data/work/scenic/chicken_NSC_AUC_score_df_with_meta.tsv"),
  sep = "\t",
  data.table = FALSE
)
colnames(score_df_with_meta)[1:10]

library(ggpubr)

if (.mode == "combined") {
  library(patchwork)

  p1 <- local({
    tf <- "SOX9"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "aNSC"),
      c("NSC", "neuroblast"),
      c("NSC", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p1 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p1
  })

  p2 <- local({
    tf <- "NFYC"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "aNSC"),
      c("NSC", "neuroblast"),
      c("NSC", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p2 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p2
  })

  p3 <- local({
    tf <- "GLI3"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "aNSC"),
      c("NSC", "neuroblast"),
      c("NSC", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p3 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p3
  })

  p4 <- local({
    tf <- "JUN"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "aNSC"),
      c("NSC", "neuroblast"),
      c("NSC", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p4 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p4
  })

  combined_plot <- p1 + p2 + p3 + p4 + plot_layout(ncol = 4)
  combined_plot

  p5 <- local({
    tf <- "NR2F1"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "EXC_GLU-8"),
      c("aNSC", "EXC_GLU-8"),
      c("neuroblast", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p5 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p5
  })

  p6 <- local({
    tf <- "MEIS1"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "EXC_GLU-8"),
      c("aNSC", "EXC_GLU-8"),
      c("neuroblast", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p6 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p6
  })

  p7 <- local({
    tf <- "MEIS2"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "EXC_GLU-8"),
      c("aNSC", "EXC_GLU-8"),
      c("neuroblast", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p7 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p7
  })

  p8 <- local({
    tf <- "ZBTB18"
    plot_df <- score_df_with_meta %>%
      select(all_of(tf), celltype_final) %>%
      filter(
        !is.na(.data[[tf]]),
        !is.na(celltype_final)
      )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    plot_df_sample <- plot_df %>%
      group_by(celltype_final) %>%
      group_modify(~{
        .x[sample(
          seq_len(nrow(.x)),
          min(40, nrow(.x))
        ), ]
      }) %>%
      ungroup()
    my_comparisons <- list(
      c("NSC", "EXC_GLU-8"),
      c("aNSC", "EXC_GLU-8"),
      c("neuroblast", "EXC_GLU-8")
    )
    plot_df$tf_name <- tf
    cell_colors <- c(
      'aNSC' = '#F0635C',
      'NSC' = '#E7F4E2',
      'EXC_GLU-8' = '#F0C889',
      'neuroblast' = '#B5D9CD'
    )
    plot_df$celltype_final <- factor(
      plot_df$celltype_final,
      levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
    )
    p8 <-ggplot(plot_df, aes(x = celltype_final, y = .data[[tf]], fill = celltype_final)) +
      geom_boxplot(
        color = "black",
        outlier.shape = 16,
        outlier.size = 1,
        outlier.alpha = 0.7,
        alpha = 0.9,
        linewidth = 0.7
      ) +
      stat_compare_means(
        comparisons = my_comparisons,
        method = "wilcox.test",
        label = "p.signif"
      ) +
      scale_fill_manual(values = cell_colors) +
      facet_grid(cols = vars(tf_name), scales = "free_y") +
      labs(
        x = "Cell type",
        y = "Gene-based eRegulon AUC score"
      ) +
      theme_bw() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", colour = "black"),
        axis.title.y = element_text(size = 16, face = "bold", colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, colour = "black"),
        strip.text = element_text(size = 15, face = "bold", colour = "black"),
        plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(colour = "black", linewidth = 0.8),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        legend.position = "none"
      )
    p8
  })

  combined_plot <- (p1 + p2 + p3 + p4) / (p5 + p6 + p7 + p8) +
                   plot_layout(guides = "collect")

  combined_plot <- p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 +
                   plot_layout(ncol = 4)
  combined_plot
  ggsave(.output("/data/work/plot/NSC_IMN_eRegulon_combined_plot.pdf"), plot = combined_plot, width =16, height = 10)
}

if (.mode == "preview") {
  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  tf <- "JUN"
  plot_df <- score_df_with_meta %>%
    select(all_of(tf), celltype_final) %>%
    filter(
      !is.na(.data[[tf]]),
      !is.na(celltype_final)
    )
  plot_df$celltype_final <- factor(
    plot_df$celltype_final,
    levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
  )
  plot_df_sample <- plot_df %>%
    group_by(celltype_final) %>%
    group_modify(~{
      .x[sample(
        seq_len(nrow(.x)),
        min(40, nrow(.x))
      ), ]
    }) %>%
    ungroup()
  my_comparisons <- list(
    c("NSC", "aNSC"),
    c("NSC", "neuroblast"),
    c("NSC", "EXC_GLU-8")
  )
  plot_df$tf_name <- tf
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
   facet_grid(cols = vars(tf_name))+
    geom_boxplot(
        fill = "#69b3a2",
      color = "black",
      outlier.shape = NA,
      alpha = 0.8
    ) +
      stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    labs(
      x = "Cell type",
      y = "Gene-based eRegulon mean expression score"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "none"
    )
  print(preview)

  str(plot_df)
  head(plot_df)

  library(ggplot2)
  library(ggpubr)
  cell_colors <- c(
    'aNSC' = '#F0635C',
    'NSC'  = '#E7F4E2',
    'EXC_GLU-8' = '#F0C889',
    'neuroblast'   = '#B5D9CD'
  )
  ns_df <- plot_df %>% filter(celltype_final == "NSC")
  ymin <- min(ns_df$JUN, na.rm = TRUE)
  ymax <- max(ns_df$JUN, na.rm = TRUE)
  x_pos <- which(levels(factor(plot_df$celltype_final)) == "NSC")
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
  annotate(
    "rect",
    xmin = x_pos - 0.5,
    xmax = x_pos + 0.5,
    ymin = -Inf,
    ymax = Inf,
    fill = "grey80",
    alpha = 0.3
  ) +
    geom_boxplot(
      color = "black",
      outlier.shape = 16,
      outlier.size = 1,
      outlier.alpha = 0.7,
      alpha = 0.9,
      linewidth = 0.7
    ) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    scale_fill_manual(values = cell_colors) +
    labs(
      x = "Cell type",
      y = "Gene-based eRegulon AUC score"
    ) +
    theme_bw() +
    theme(
      axis.title.x = element_text(
        size = 16,
        face = "bold",
        colour = "black"
      ),
      axis.title.y = element_text(
        size = 16,
        face = "bold",
        colour = "black"
      ),
      axis.text.x = element_text(
        size = 14,
        colour = "black",
        angle = 45,
        hjust = 1
      ),
      axis.text.y = element_text(
        size = 14,
        colour = "black"
      ),
      strip.text = element_text(
        size = 15,
        face = "bold",
        colour = "black"
      ),
      plot.title = element_text(
        size = 18,
        face = "bold",
        colour = "black",
        hjust = 0.5
      ),
      panel.grid = element_blank(),
      panel.border = element_rect(
        colour = "black",
        linewidth = 0.8
      ),
      axis.line = element_line(
        colour = "black",
        linewidth = 0.8
      ),
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.8
      ),
      legend.position = "none"
    )+ facet_grid(cols = vars(tf_name))
  print(preview)

  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  tf <- "JUN"
  plot_df <- score_df_with_meta %>%
    select(all_of(tf), celltype_final) %>%
    filter(
      !is.na(.data[[tf]]),
      !is.na(celltype_final)
    )
  plot_df$celltype_final <- factor(
    plot_df$celltype_final,
    levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
  )
  my_comparisons <- list(
    c("NSC", "aNSC"),
    c("NSC", "neuroblast"),
    c("NSC", "EXC_GLU-8")
  )
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
    geom_boxplot(
        fill = "#69b3a2",
      color = "black",
      outlier.shape = NA,
      alpha = 0.8
    ) +
      stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    labs(
      title = tf,
      x = "Cell type",
      y = "Gene-based eRegulon mean expression score"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "none"
    )
  print(preview)

  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  tf <- "NR2F1"
  plot_df <- score_df_with_meta %>%
    select(all_of(tf), celltype_final) %>%
    filter(
      !is.na(.data[[tf]]),
      !is.na(celltype_final)
    )
  plot_df$celltype_final <- factor(
    plot_df$celltype_final,
    levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
  )
  my_comparisons <- list(
    c("NSC", "EXC_GLU-8"),
    c("aNSC", "EXC_GLU-8"),
    c("neuroblast", "EXC_GLU-8")
  )
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
    geom_boxplot(
        fill = "#69b3a2",
      color = "black",
      outlier.shape = NA,
      alpha = 0.8
    ) +
    geom_jitter(
      width = 0.2,
      size = 0.5,
      alpha = 0.4
    ) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    labs(
      title = tf,
      x = "Cell type",
      y = "Gene-based eRegulon mean expression score"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "none"
    )
  print(preview)

  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  tf <- "ZBTB18"
  plot_df <- score_df_with_meta %>%
    select(all_of(tf), celltype_final) %>%
    filter(
      !is.na(.data[[tf]]),
      !is.na(celltype_final)
    )
  plot_df$celltype_final <- factor(
    plot_df$celltype_final,
    levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
  )
  my_comparisons <- list(
    c("NSC", "EXC_GLU-8"),
    c("aNSC", "EXC_GLU-8"),
    c("neuroblast", "EXC_GLU-8")
  )
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
    geom_boxplot(
        fill = "#69b3a2",
      color = "black",
      outlier.shape = NA,
      alpha = 0.8
    ) +
    geom_jitter(
      width = 0.2,
      size = 0.5,
      alpha = 0.4
    ) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    labs(
      title = tf,
      x = "Cell type",
      y = "Gene-based eRegulon mean expression score"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "none"
    )
  print(preview)

  library(ggplot2)
  library(dplyr)
  library(ggpubr)
  tf <- "MEIS1"
  plot_df <- score_df_with_meta %>%
    select(all_of(tf), celltype_final) %>%
    filter(
      !is.na(.data[[tf]]),
      !is.na(celltype_final)
    )
  plot_df$celltype_final <- factor(
    plot_df$celltype_final,
    levels = c("NSC", "aNSC", "neuroblast", "EXC_GLU-8")
  )
  my_comparisons <- list(
    c("NSC", "EXC_GLU-8"),
    c("aNSC", "EXC_GLU-8"),
    c("neuroblast", "EXC_GLU-8")
  )
  preview <- ggplot(
    plot_df,
    aes(
      x = celltype_final,
      y = .data[[tf]],
      fill = celltype_final
    )
  ) +
    geom_boxplot(
        fill = "#69b3a2",
      color = "black",
      outlier.shape = NA,
      alpha = 0.8
    ) +
    geom_jitter(
      width = 0.2,
      size = 0.5,
      alpha = 0.4
    ) +
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      label = "p.signif"
    ) +
    labs(
      title = tf,
      x = "Cell type",
      y = "Gene-based eRegulon mean expression score"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "none"
    )
  print(preview)
}
