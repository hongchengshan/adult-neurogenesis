#!/usr/bin/env Rscript
# =============================================================================
# NB_doublet_QC.R
# Is the neuroblast-like (NB) population (OL-compartment clusters 4/5) a
# neuron–oligodendrocyte doublet / ambient-RNA artefact?
#
# Modules (each runs independently; a failure in one does not stop the others)
#   1  DoubletFinder pANN of NB vs Oligo / OPC / IOL / mature Ex / IMN / DF doublets
#   2  Library size (nCount, nFeature) per group, per library + library-level paired test
#   3  Single-nucleus co-detection of OL and neuronal genes vs synthetic Oligo+Ex doublets
#   4  scDblFinder, an independent second doublet caller, run on the pre-DoubletFinder libraries
#   5  DecontX ambient-RNA correction, NB markers before and after
#   6  NB abundance across species, individuals and libraries vs library loading
#
# Usage (run from any directory; all arguments are optional key=value):
#   Rscript NB_doublet_QC.R \
#     tele=/data/work/hecker/pica_reanno.rds \
#     df_dir=/data/work/pica_serica/data/doubletfinder_9samples \
#     ol=/data/work/three_species_OL_obj_individual.rds \
#     out=/data/work/NB_doublet_QC \
#     modules=1,2,3,4,5,6
#
# Read-only on all inputs. Writes only into a NEW output directory.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
})
set.seed(20261216)

# ---------------------------------------------------------------- arguments --
defaults <- list(
  tele      = "/data/work/hecker/pica_reanno.rds",            # magpie full object, carries celltype_new
  df_dir    = "/data/work/pica_serica/data/doubletfinder_9samples",
  ol        = "/data/work/three_species_OL_obj_individual.rds",
  out       = paste0("/data/work/NB_doublet_QC_", format(Sys.Date(), "%Y%m%d")),
  label_col = "celltype_new",     # contains NB, IMNs, NSC, aNSC + original labels
  broad_col = "anno_level_1",     # Oligo, IOL, OPC, OPC(NB), Excitatory, ...
  sample_col = "sample",
  nb_label  = "NB",
  imn_label = "IMNs",
  ol_genes  = "PLP1,MBP,MOBP,MOG,MAG,CLDN11",
  neu_genes = "SNAP25,SYT1,SLC17A6,RBFOX3,STMN2,CELF4",
  n_synth   = "2000",             # synthetic doublets per library
  modules   = "1,2,3,4,5,6"
)
args <- commandArgs(trailingOnly = TRUE)
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2 || !kv[1] %in% names(defaults)) stop("Unknown argument: ", a)
  defaults[[kv[1]]] <- kv[2]
}
P <- defaults
modules <- as.integer(strsplit(P$modules, ",")[[1]])
if (dir.exists(P$out)) stop("Output directory exists, choose a new one: ", P$out)
dir.create(P$out, recursive = TRUE)
logf <- file.path(P$out, "run_log.txt")
say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S "), ...); message(m); cat(m, "\n", file = logf, append = TRUE) }
save_csv <- function(x, name) write.csv(x, file.path(P$out, name), row.names = FALSE)
save_plot <- function(p, name, w = 10, h = 6) ggsave(file.path(P$out, name), p, width = w, height = h)
run_module <- function(id, title, expr) {
  if (!id %in% modules) return(invisible(NULL))
  say("==== Module ", id, ": ", title, " ====")
  tryCatch(expr, error = function(e) say("!! Module ", id, " failed: ", conditionMessage(e)))
}
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)
say("Parameters: ", paste(names(P), unlist(P), sep = "=", collapse = " | "))
say("Seurat ", as.character(packageVersion("Seurat")))

get_counts <- function(obj, assay = "RNA") {
  a <- obj[[assay]]
  if (inherits(a, "Assay5")) {
    if (length(SeuratObject::Layers(a, search = "counts")) > 1) a <- SeuratObject::JoinLayers(a)
    SeuratObject::LayerData(a, layer = "counts")
  } else {
    SeuratObject::GetAssayData(obj, assay = assay, slot = "counts")
  }
}
split_genes <- function(s) trimws(strsplit(s, ",")[[1]])

# Holds verdict lines for summary.md
VERDICT <- list()
add_verdict <- function(module, criterion, value, pass) {
  VERDICT[[length(VERDICT) + 1]] <<- data.frame(module = module, criterion = criterion,
    value = value, supports_real_population = ifelse(is.na(pass), "NA", ifelse(pass, "YES", "ATTENTION")))
}

# ------------------------------------------------------ load magpie object --
say("Loading magpie object: ", P$tele)
tele <- readRDS(P$tele)
meta <- tele@meta.data
for (cc in c(P$label_col, P$broad_col, P$sample_col))
  if (!cc %in% colnames(meta)) stop("Missing metadata column in tele object: ", cc)
meta$cell <- rownames(meta)
meta$sample <- as.character(meta[[P$sample_col]])
lab   <- as.character(meta[[P$label_col]])
broad <- as.character(meta[[P$broad_col]])

# Analysis groups
grp <- rep("Other", nrow(meta))
grp[broad == "Excitatory"] <- "Ex_mature"
grp[lab == P$imn_label]    <- "IMN"
grp[broad == "Oligo"]      <- "Oligo"
grp[broad == "IOL"]        <- "IOL"
grp[broad == "OPC"]        <- "OPC"
grp[lab == P$nb_label]     <- "NB"            # NB overrides broad label (incl. OPC(NB))
meta$group <- factor(grp, levels = c("NB", "Oligo", "IOL", "OPC", "Ex_mature", "IMN", "Other"))
say("Group sizes: ", paste(names(table(meta$group)), table(meta$group), sep = "=", collapse = ", "))
if (sum(meta$group == "NB") == 0) stop("No NB cells found with ", P$label_col, " == ", P$nb_label)
save_csv(as.data.frame.matrix(table(meta$sample, meta$group)) %>% tibble::rownames_to_column("library"),
         "00_group_counts_by_library.csv")
if (!"nCount_RNA" %in% colnames(meta)) {
  cnt0 <- get_counts(tele); meta$nCount_RNA <- colSums(cnt0); meta$nFeature_RNA <- colSums(cnt0 > 0); rm(cnt0)
}
focus <- c("NB", "Oligo", "OPC", "Ex_mature", "IMN")

# Match tele cell names to raw barcodes in the per-library DoubletFinder objects.
# Cell names in tele = "<sample>_<rawbarcode>" (add.cell.ids in doubletfinder.R),
# possibly with an extra prefix or a "_<k>" uniqueness suffix.
core_barcode <- function(cells, samples) {
  out <- character(length(cells))
  for (s in unique(samples)) {
    i <- which(samples == s)
    out[i] <- sub(paste0("^.*?", s, "_"), "", cells[i], perl = TRUE)
  }
  out
}
meta$core <- core_barcode(meta$cell, meta$sample)
meta$key  <- paste(meta$sample, meta$core, sep = "|")

# ---------------------------------------- load DoubletFinder libraries once --
DF <- NULL; DF_counts <- list()
need_df <- any(c(1, 2, 4) %in% modules)
if (need_df) {
  files <- list.files(P$df_dir, pattern = "_doubletfinder\\.rds$", full.names = TRUE)
  say("DoubletFinder files found: ", length(files))
  for (f in files) {
    o <- readRDS(f)
    s <- if ("sample" %in% colnames(o@meta.data)) as.character(o$sample[1]) else sub("_doubletfinder\\.rds$", "", basename(f))
    m <- data.frame(sample = s, raw = colnames(o), doublet_class = o$doublet_class,
                    doublet_score = o$doublet_score, nCount_RNA = o$nCount_RNA,
                    nFeature_RNA = o$nFeature_RNA, stringsAsFactors = FALSE)
    DF <- rbind(DF, m)
    if (4 %in% modules) DF_counts[[s]] <- get_counts(o)
    rm(o); gc(verbose = FALSE)
  }
  DF$key <- paste(DF$sample, DF$raw, sep = "|")
  mi <- match(meta$key, DF$key)
  # retry after removing a trailing uniqueness suffix
  miss <- is.na(mi)
  if (any(miss)) {
    alt <- paste(meta$sample[miss], sub("_[0-9]+$", "", meta$core[miss]), sep = "|")
    mi[miss] <- match(alt, DF$key)
  }
  meta$df_row <- mi
  mr <- meta %>% group_by(sample) %>% summarise(n = n(), matched = sum(!is.na(df_row)), rate = matched / n)
  save_csv(mr, "00_barcode_matching_rate.csv")
  say("Barcode matching rate overall: ", round(mean(!is.na(meta$df_row)) * 100, 2), "%")
  if (mean(!is.na(meta$df_row)) < 0.95)
    say("!! Matching < 95%. Check cell-name prefixes before interpreting Modules 1 and 4.")
  # prefer pANN carried in tele metadata if present
  if ("doublet_score" %in% colnames(meta)) {
    meta$pANN <- meta$doublet_score
    ok <- !is.na(meta$df_row)
    say("Consistency of tele$doublet_score with DF files (r): ",
        round(suppressWarnings(cor(meta$pANN[ok], DF$doublet_score[meta$df_row[ok]])), 4))
  } else meta$pANN <- DF$doublet_score[meta$df_row]
}

# ===================================================== Module 1: pANN ========
run_module(1, "DoubletFinder pANN", {
  dbl <- DF[DF$doublet_class == "Doublet", ]
  d1 <- rbind(
    meta %>% filter(group %in% focus) %>% transmute(sample, group = as.character(group), pANN),
    data.frame(sample = dbl$sample, group = "DF_doublet", pANN = dbl$doublet_score)
  ) %>% filter(!is.na(pANN))
  d1$group <- factor(d1$group, levels = c(focus, "DF_doublet"))
  tab <- d1 %>% group_by(sample, group) %>%
    summarise(n = n(), median_pANN = median(pANN), q90_pANN = quantile(pANN, 0.9), .groups = "drop")
  save_csv(tab, "01_pANN_by_group_library.csv")
  pooled <- d1 %>% group_by(group) %>% summarise(n = n(), median = median(pANN), q90 = quantile(pANN, .9))
  save_csv(pooled, "01_pANN_by_group_pooled.csv")
  p <- ggplot(d1, aes(group, pANN, fill = group)) + geom_violin(scale = "width") +
    geom_boxplot(width = .15, outlier.shape = NA, fill = "white") + facet_wrap(~sample, nrow = 3) +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    labs(title = "DoubletFinder pANN (DF_doublet = nuclei removed as doublets)")
  save_plot(p, "01_pANN_violin.pdf", 12, 9)
  nb  <- pooled$median[pooled$group == "NB"]
  ref <- max(pooled$median[pooled$group %in% c("Oligo", "Ex_mature")])
  dd  <- pooled$median[pooled$group == "DF_doublet"]
  add_verdict("1 pANN", "median pANN NB vs max(Oligo, Ex_mature) vs removed doublets",
              sprintf("NB %.3f | ref %.3f | DF_doublet %.3f", nb, ref, dd),
              nb <= 1.5 * ref && nb < 0.5 * dd)
})

# ============================================ Module 2: library size =========
run_module(2, "Library size", {
  d2 <- meta %>% filter(group %in% focus) %>% select(sample, group, nCount_RNA, nFeature_RNA)
  d2$group <- droplevels(d2$group)
  tab <- d2 %>% group_by(sample, group) %>%
    summarise(n = n(), med_nCount = median(nCount_RNA), med_nFeature = median(nFeature_RNA), .groups = "drop")
  save_csv(tab, "02_libsize_by_group_library.csv")
  # library-level paired comparisons (each library = one unit; NB needs >= 10 nuclei)
  wide <- tab %>% filter(n >= 10) %>% select(sample, group, med_nCount) %>%
    tidyr::pivot_wider(names_from = group, values_from = med_nCount)
  res <- lapply(c("Oligo", "OPC", "Ex_mature", "IMN"), function(g) {
    if (!all(c("NB", g) %in% colnames(wide))) return(NULL)
    x <- wide[complete.cases(wide[, c("NB", g)]), ]
    if (nrow(x) < 3) return(NULL)
    data.frame(comparison = paste("NB vs", g), n_libraries = nrow(x),
               median_ratio_NB_over_ref = median(x$NB / x[[g]]),
               paired_wilcoxon_p = suppressWarnings(wilcox.test(x$NB, x[[g]], paired = TRUE)$p.value))
  })
  res <- do.call(rbind, res); save_csv(res, "02_libsize_library_level_tests.csv")
  dl <- tidyr::pivot_longer(d2, c(nCount_RNA, nFeature_RNA))
  p <- ggplot(dl, aes(group, value, fill = group)) + geom_violin(scale = "width") +
    geom_boxplot(width = .15, outlier.shape = NA, fill = "white") + scale_y_log10() +
    facet_grid(name ~ sample, scales = "free_y") + theme_bw() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "none")
  save_plot(p, "02_libsize_violin.pdf", 16, 7)
  pooled <- d2 %>% group_by(group) %>% summarise(med = median(nCount_RNA))
  nb <- pooled$med[pooled$group == "NB"]; ref <- max(pooled$med[pooled$group %in% c("Oligo", "Ex_mature")])
  add_verdict("2 libsize", "median nCount NB / max(Oligo, Ex_mature)", sprintf("%.2f", nb / ref), nb / ref <= 1.2)
})

# ======================== Module 3: co-detection + synthetic doublets ========
run_module(3, "OL/neuronal co-detection vs synthetic doublets", {
  cnt <- get_counts(tele)
  olg <- intersect(split_genes(P$ol_genes), rownames(cnt))
  neg <- intersect(split_genes(P$neu_genes), rownames(cnt))
  say("OL genes used: ", paste(olg, collapse = ","), " | neuronal genes used: ", paste(neg, collapse = ","))
  if (length(olg) < 3 || length(neg) < 3) stop("Fewer than 3 genes matched in a set. Check gene symbols (crow annotation).")
  sub_ol <- cnt[olg, , drop = FALSE]; sub_ne <- cnt[neg, , drop = FALSE]
  metrics <- function(ol_mat, ne_mat, ncount) {
    ol_det <- colSums(ol_mat > 0); ne_det <- colSums(ne_mat > 0)
    data.frame(ol_detected = ol_det, neu_detected = ne_det,
               OL_pos = ol_det >= 2, NEU_pos = ne_det >= 2,
               co_pos = ol_det >= 2 & ne_det >= 2,
               OL_umi_frac = colSums(ol_mat) / ncount, nCount = ncount)
  }
  real <- cbind(meta[, c("sample", "group")], metrics(sub_ol, sub_ne, meta$nCount_RNA))
  real <- real[real$group %in% focus, ]
  # synthetic doublets inside each library: Oligo + Ex_mature, and OPC + Ex_mature
  nS <- as.integer(P$n_synth); syn <- list()
  for (s in unique(meta$sample)) for (pair in list(c("Oligo", "Ex_mature"), c("OPC", "Ex_mature"))) {
    a <- which(meta$sample == s & meta$group == pair[1]); b <- which(meta$sample == s & meta$group == pair[2])
    if (length(a) < 20 || length(b) < 20) next
    ia <- sample(a, nS, replace = TRUE); ib <- sample(b, nS, replace = TRUE)
    m <- metrics(sub_ol[, ia] + sub_ol[, ib], sub_ne[, ia] + sub_ne[, ib],
                 meta$nCount_RNA[ia] + meta$nCount_RNA[ib])
    syn[[length(syn) + 1]] <- cbind(data.frame(sample = s, group = paste0("SYN_", pair[1], "+Ex")), m)
  }
  allm <- rbind(real, do.call(rbind, syn)); rownames(allm) <- NULL
  allm$group <- factor(allm$group, levels = c(focus, "SYN_Oligo+Ex", "SYN_OPC+Ex"))
  tab <- allm %>% group_by(sample, group) %>%
    summarise(n = n(), frac_OL_pos = mean(OL_pos), frac_NEU_pos = mean(NEU_pos),
              frac_co_pos = mean(co_pos), med_OL_umi_frac = median(OL_umi_frac),
              med_nCount = median(nCount), .groups = "drop")
  save_csv(tab, "03_codetection_by_group_library.csv")
  pooled <- allm %>% group_by(group) %>%
    summarise(n = n(), frac_OL_pos = mean(OL_pos), frac_NEU_pos = mean(NEU_pos),
              frac_co_pos = mean(co_pos), med_OL_umi_frac = median(OL_umi_frac), med_nCount = median(nCount))
  save_csv(pooled, "03_codetection_pooled.csv")
  p1 <- ggplot(tab, aes(group, frac_co_pos, colour = group)) + geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = .15) + theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    labs(y = "fraction co-positive (>=2 OL & >=2 neuronal genes)", title = "Each point = one library")
  p2 <- ggplot(allm, aes(ol_detected, neu_detected)) + geom_bin2d(bins = 7) +
    facet_wrap(~group, nrow = 2) + scale_fill_viridis_c(trans = "log10") + theme_bw() +
    labs(x = "# OL genes detected", y = "# neuronal genes detected")
  save_plot(p1, "03_copositive_by_library.pdf", 8, 5); save_plot(p2, "03_codetection_heatmap.pdf", 12, 6)
  nb <- pooled$frac_co_pos[pooled$group == "NB"]; sy <- pooled$frac_co_pos[pooled$group == "SYN_Oligo+Ex"]
  add_verdict("3 co-detection", "co-positive fraction NB vs synthetic Oligo+Ex doublets",
              sprintf("NB %.3f | synthetic %.3f", nb, sy), nb < 0.5 * sy)
  nbc <- pooled$med_nCount[pooled$group == "NB"]; syc <- pooled$med_nCount[pooled$group == "SYN_Oligo+Ex"]
  add_verdict("3 co-detection", "median nCount NB / synthetic doublets", sprintf("%.2f", nbc / syc), nbc / syc < 0.8)
  rm(cnt, sub_ol, sub_ne); gc(verbose = FALSE)
})

# ========================================== Module 4: scDblFinder ============
run_module(4, "scDblFinder (independent caller)", {
  if (!has_pkg("scDblFinder") || !has_pkg("SingleCellExperiment"))
    stop("Install Bioconductor packages scDblFinder and SingleCellExperiment.")
  res <- list()
  for (s in names(DF_counts)) {
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = DF_counts[[s]]))
    sce <- scDblFinder::scDblFinder(sce)        # dbr = NULL: ~1% per 1,000 cells, platform-default
    res[[s]] <- data.frame(key = paste(s, colnames(sce), sep = "|"),
                           scDbl_score = sce$scDblFinder.score, scDbl_class = as.character(sce$scDblFinder.class))
    say(s, ": scDblFinder called ", sum(sce$scDblFinder.class == "doublet"), " / ", ncol(sce),
        " (", round(100 * mean(sce$scDblFinder.class == "doublet"), 2), "%)")
  }
  sd <- do.call(rbind, res)
  DFx <- merge(DF, sd, by = "key", all.x = TRUE)
  save_csv(as.data.frame.matrix(table(DF = DFx$doublet_class, scDblFinder = DFx$scDbl_class)) %>%
             tibble::rownames_to_column("DoubletFinder"), "04_DF_vs_scDblFinder_all_barcodes.csv")
  lib <- DFx %>% group_by(sample) %>% summarise(n_barcodes = n(), DF_rate = mean(doublet_class == "Doublet"),
                                                scDbl_rate = mean(scDbl_class == "doublet", na.rm = TRUE))
  save_csv(lib, "04_doublet_rate_by_library.csv")
  meta$scDbl_class <- sd$scDbl_class[match(DF$key[meta$df_row], sd$key)]
  meta$scDbl_score <- sd$scDbl_score[match(DF$key[meta$df_row], sd$key)]
  tab <- meta %>% filter(group %in% c(focus, "Other"), !is.na(scDbl_class)) %>% group_by(group) %>%
    summarise(n = n(), scDbl_doublet_rate = mean(scDbl_class == "doublet"), med_score = median(scDbl_score))
  save_csv(tab, "04_scDblFinder_on_retained_singlets_by_group.csv")
  tabl <- meta %>% filter(group %in% focus, !is.na(scDbl_class)) %>% group_by(sample, group) %>%
    summarise(n = n(), scDbl_doublet_rate = mean(scDbl_class == "doublet"), .groups = "drop")
  save_csv(tabl, "04_scDblFinder_by_group_library.csv")
  p <- ggplot(meta %>% filter(group %in% focus, !is.na(scDbl_score)), aes(group, scDbl_score, fill = group)) +
    geom_violin(scale = "width") + geom_boxplot(width = .15, outlier.shape = NA, fill = "white") + theme_bw() +
    theme(legend.position = "none") + labs(title = "scDblFinder score among DoubletFinder singlets")
  save_plot(p, "04_scDblFinder_score.pdf", 7, 5)
  nb <- tab$scDbl_doublet_rate[tab$group == "NB"]
  allr <- mean(meta$scDbl_class == "doublet", na.rm = TRUE)
  add_verdict("4 scDblFinder", "scDblFinder doublet rate in NB vs all retained nuclei",
              sprintf("NB %.3f | all %.3f", nb, allr), nb <= 2 * allr)
  write.csv(meta[, c("cell", "sample", "group", "scDbl_score", "scDbl_class")],
            gzfile(file.path(P$out, "04_scDblFinder_per_nucleus.csv.gz")), row.names = FALSE)
})

# ============================================== Module 5: DecontX ============
run_module(5, "DecontX ambient RNA", {
  if (!has_pkg("celda")) stop("Install Bioconductor package celda for DecontX.")
  cnt <- get_counts(tele)
  clcol <- grep("Tele_integrated_snn_res\\.0\\.9$", colnames(meta), value = TRUE)[1]
  z <- if (!is.na(clcol)) as.character(meta[[clcol]]) else as.character(meta$group)
  z[meta$group == "NB"] <- "NB"                       # keep NB as its own cluster
  say("DecontX clusters from: ", ifelse(is.na(clcol), "group", clcol), "; this can take a while")
  dx <- celda::decontX(x = cnt, z = z, batch = meta$sample, verbose = FALSE)
  meta$contamination <- dx$contamination
  dc <- dx$decontXcounts
  olg <- intersect(split_genes(P$ol_genes), rownames(cnt)); neg <- intersect(split_genes(P$neu_genes), rownames(cnt))
  summ <- function(m, tag) {
    data.frame(group = meta$group, OL_det = colSums(m[olg, , drop = FALSE] >= 1),
               NEU_det = colSums(m[neg, , drop = FALSE] >= 1),
               OL_umi = colSums(m[olg, , drop = FALSE]), NEU_umi = colSums(m[neg, , drop = FALSE])) %>%
      filter(group %in% focus) %>% group_by(group) %>%
      summarise(frac_OL_pos = mean(OL_det >= 2), frac_NEU_pos = mean(NEU_det >= 2),
                mean_OL_umi = mean(OL_umi), mean_NEU_umi = mean(NEU_umi)) %>% mutate(state = tag)
  }
  before_after <- rbind(summ(cnt, "raw"), summ(round(dc), "decontX"))
  save_csv(before_after, "05_decontX_markers_before_after.csv")
  ct <- meta %>% filter(group %in% focus) %>% group_by(group) %>%
    summarise(median_contamination = median(contamination), q90 = quantile(contamination, .9))
  save_csv(ct, "05_decontX_contamination_by_group.csv")
  # marker panel shown in Fig. S2C, before vs after
  panel <- intersect(c("SLC17A6", "SNAP25", "EPHA5", "DCX", "SOX10", "VCAN", "PDGFRA", "PLP1", "MBP"), rownames(cnt))
  nbcells <- meta$group == "NB"
  pm <- data.frame(gene = panel,
                   NB_raw_frac_detected = rowMeans(cnt[panel, nbcells, drop = FALSE] > 0),
                   NB_decontX_frac_detected = rowMeans(round(dc[panel, nbcells, drop = FALSE]) > 0),
                   NB_raw_mean = rowMeans(cnt[panel, nbcells, drop = FALSE]),
                   NB_decontX_mean = rowMeans(dc[panel, nbcells, drop = FALSE]))
  save_csv(pm, "05_decontX_NB_marker_panel.csv")
  p <- ggplot(meta %>% filter(group %in% focus), aes(group, contamination, fill = group)) +
    geom_violin(scale = "width") + geom_boxplot(width = .15, outlier.shape = NA, fill = "white") +
    theme_bw() + theme(legend.position = "none") + labs(title = "DecontX estimated contamination")
  save_plot(p, "05_decontX_contamination.pdf", 7, 5)
  r <- before_after %>% filter(group == "NB")
  keep_neu <- r$frac_NEU_pos[r$state == "decontX"] / r$frac_NEU_pos[r$state == "raw"]
  keep_ol  <- r$frac_OL_pos[r$state == "decontX"] / max(r$frac_OL_pos[r$state == "raw"], 1e-9)
  add_verdict("5 DecontX", "NB neuronal-positive fraction retained after correction (decontX/raw)",
              sprintf("%.2f (OL-positive retained %.2f)", keep_neu, keep_ol), keep_neu >= 0.8)
  rm(cnt, dc, dx); gc(verbose = FALSE)
})

# ======================================== Module 6: abundance / loading ======
run_module(6, "NB abundance across species, individuals, libraries", {
  # magpie libraries: NB fraction vs number of barcodes loaded (doublets scale with loading)
  lib <- meta %>% group_by(sample) %>% summarise(n_retained = n(), n_NB = sum(group == "NB"), NB_frac = n_NB / n_retained)
  if (!is.null(DF)) lib <- lib %>% left_join(DF %>% count(sample, name = "n_barcodes_preDF"), by = "sample")
  xcol <- if ("n_barcodes_preDF" %in% colnames(lib)) "n_barcodes_preDF" else "n_retained"
  ct <- suppressWarnings(cor.test(lib[[xcol]], lib$NB_frac, method = "spearman"))
  save_csv(lib, "06_magpie_NB_fraction_vs_loading.csv")
  p <- ggplot(lib, aes(.data[[xcol]], NB_frac, label = sample)) + geom_point(size = 3) +
    geom_text(vjust = -0.8, size = 3) + theme_bw() +
    labs(x = xcol, y = "NB fraction of retained nuclei",
         title = sprintf("Spearman rho = %.2f, P = %.2g", ct$estimate, ct$p.value))
  save_plot(p, "06_magpie_NB_fraction_vs_loading.pdf", 6, 5)
  add_verdict("6 abundance", "Spearman rho, magpie NB fraction vs library loading (positive & significant = doublet-like)",
              sprintf("rho %.2f, P %.2g", ct$estimate, ct$p.value), !(ct$estimate > 0 && ct$p.value < 0.05))
  # three species from the integrated OL object
  if (file.exists(P$ol)) {
    ol <- readRDS(P$ol); om <- ol@meta.data
    if (!"individual" %in% colnames(om) && "species" %in% colnames(om)) om$individual <- om$species
    sp <- rep(NA_character_, nrow(om)); id <- as.character(om$individual)
    sp[grepl("^CHK|^sample_[12]_", id)] <- "chicken"; sp[grepl("^pica", id)] <- "magpie"; sp[grepl("^ZF", id)] <- "zebra_finch"
    om$sp <- sp
    clu <- as.character(om$seurat_clusters)
    ab <- data.frame(species = om$sp, individual = id, NB = clu %in% c("4", "5"), nCount = om$nCount_RNA) %>%
      group_by(species, individual) %>%
      summarise(n_OL_compartment = n(), n_NB = sum(NB), NB_frac_of_OL = mean(NB),
                med_nCount_NB = median(nCount[NB]), med_nCount_nonNB = median(nCount[!NB]), .groups = "drop")
    save_csv(ab, "06_three_species_NB_by_individual.csv")
    add_verdict("6 abundance", "NB present in every individual of all three species",
                paste0(sum(ab$n_NB > 0), "/", nrow(ab), " individuals"), all(ab$n_NB > 0))
    rm(ol); gc(verbose = FALSE)
  } else say("OL three-species object not found, skipped cross-species part: ", P$ol)
})

# ================================================================ summary ====
V <- if (length(VERDICT)) do.call(rbind, VERDICT) else data.frame()
save_csv(V, "SUMMARY_verdicts.csv")
lines <- c("# NB doublet / ambient-RNA QC summary", "",
           paste0("Run: ", Sys.time()), paste0("Input: ", P$tele), "",
           "Thresholds are heuristic screening rules, not formal tests. Inspect the tables and figures.", "",
           "| Module | Criterion | Value | Supports real NB population |", "|---|---|---|---|",
           if (nrow(V)) apply(V, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
           "", "Rules: pANN NB <= 1.5x reference and < 0.5x removed doublets; nCount NB <= 1.2x reference;",
           "co-positive NB < 0.5x synthetic; nCount NB < 0.8x synthetic; scDblFinder NB rate <= 2x overall;",
           "DecontX keeps >= 80% of NB neuronal positivity; NB fraction not positively tied to loading; NB in all individuals.")
writeLines(lines, file.path(P$out, "SUMMARY.md"))
capture.output(sessionInfo(), file = file.path(P$out, "sessionInfo.txt"))
say("Done. See ", file.path(P$out, "SUMMARY.md"))
