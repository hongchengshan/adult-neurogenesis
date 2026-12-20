#!/usr/bin/env Rscript
# SI Note 7 (Table 7A): Budgerigar signature score BH-FDR and library-level paired Wilcoxon tests (Fig. 3 J-L).

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 04_Fig3JL_budgerigar_fdr_pseudobulk.R <budgerigar_brain.rds> <out_dir>")
}
budgerigar_brain <- readRDS(args[1])
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

bm <- budgerigar_brain@meta.data
st_vec <- as.character(bm$neurogenic_state)
stars <- function(p) ifelse(p <= 1e-4, "****", ifelse(p <= 1e-3, "***", ifelse(p <= 1e-2, "**", ifelse(p <= 0.05, "*", "ns"))))

specs <- list(
  list(panel = "Fig3J", score = "NSC_Score1",  target = "NSC"),
  list(panel = "Fig3K", score = "aNSC_Score1", target = "NSC"),
  list(panel = "Fig3L", score = "IMN_Score1",  target = "IMNs")
)

nuc_res <- do.call(rbind, lapply(specs, function(sp) {
  is_t <- st_vec == sp$target
  x <- bm[[sp$score]][is_t];  x <- x[!is.na(x)]
  y <- bm[[sp$score]][!is_t]; y <- y[!is.na(y)]
  wt <- suppressWarnings(wilcox.test(x, y, alternative = "two.sided"))
  rbc <- 2 * as.numeric(wt$statistic) / (as.numeric(length(x)) * as.numeric(length(y))) - 1
  data.frame(panel = sp$panel, score = sp$score, target = sp$target,
             n_target = length(x), n_rest = length(y),
             med_target = round(median(x), 4), med_rest = round(median(y), 4),
             diff_med = round(median(x) - median(y), 4),
             rank_biserial_r = round(rbc, 3), p_raw = wt$p.value)
}))
nuc_res$p_BH <- p.adjust(nuc_res$p_raw, method = "BH")
nuc_res$p_Bonf <- p.adjust(nuc_res$p_raw, method = "bonferroni")
nuc_res$sig_BH <- stars(nuc_res$p_BH)
write.csv(nuc_res, file.path(out_dir, "Fig3JL_nucleus_BH_FDR.csv"), row.names = FALSE)

pb_res <- do.call(rbind, lapply(specs, function(sp) {
  d <- data.frame(smp = as.character(bm$sample_id),
                  is_t = ifelse(st_vec == sp$target, "target", "rest"),
                  val = bm[[sp$score]]) %>% filter(!is.na(val))
  tab <- d %>% group_by(smp, is_t) %>% summarise(n = n(), med = median(val), .groups = "drop") %>%
    pivot_wider(names_from = is_t, values_from = c(n, med)) %>%
    filter(!is.na(n_target) & n_target >= 5 & !is.na(med_rest))
  wt <- suppressWarnings(wilcox.test(tab$med_target, tab$med_rest, paired = TRUE, alternative = "two.sided"))
  data.frame(panel = sp$panel, score = sp$score, target = sp$target,
             n_libraries = nrow(tab), n_higher_in_target = sum(tab$med_target > tab$med_rest),
             med_of_lib_med_target = round(median(tab$med_target), 4),
             med_of_lib_med_rest = round(median(tab$med_rest), 4),
             paired_wilcox_p = wt$p.value)
}))
pb_res$p_BH <- p.adjust(pb_res$paired_wilcox_p, method = "BH")
pb_res$sig_BH <- stars(pb_res$p_BH)
write.csv(pb_res, file.path(out_dir, "Fig3JL_pseudobulk_BH_FDR.csv"), row.names = FALSE)
print(nuc_res); print(pb_res)
