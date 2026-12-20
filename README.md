# Adult Neurogenesis Across the Avian Pallium

Analysis scripts and source tables accompanying the manuscript:

> **Conserved neurogenic states generate regionally patterned immature neurons across the avian pallium**  
> Hongcheng Shan, Kezhen Zhu, Yuhuan Mou, Lirong Hu, Jingyi Xie, Duoyuan Chen, Zhenkun Zhuang, Mengzhu Wang, Yiwei Cao, Shirui Wang, Mingshan Wang\*, Yongjie Wu\*

中文详细运行说明见 [README_zh.md](README_zh.md)。

---

## Repository Structure

| Directory / File | Description | Manuscript Figures / SI |
|---|---|---|
| `magpie_annotation/` | Magpie (*Pica serica*) snRNA-seq preprocessing, per-library DoubletFinder filtering, RPCA integration, clustering, and cell-type annotation (`magpie_counts_by_library.csv`) | Fig. 1, Fig. S1, Table S1f, Note 1 |
| `neurogenesis_annotation/` | Cross-species CCA integration (chicken, zebra finch, magpie) of astroglial/ependymal, oligodendrocyte-lineage, and excitatory compartments; embryonic chicken label transfer for NSC, aNSC, NB, and IMNs | Fig. 1F, Fig. 2, Fig. S2–S5 |
| `hdWGCNA/` | Coexpression module construction for NSC, aNSC, NB, and IMN states (`hdWGCNA_split-*.R`) | Fig. 2H–M, Fig. S6, Tables S4g–j |
| `budgerigar_annotation/` | Reanalysis of the budgerigar developmental atlas and cross-species signature scoring | Fig. 3J–O, Fig. S8, Note 3 |
| `spatial_analysis/` | Chicken spatial transcriptomics signature scoring (Scanpy) and RCTD embryonic reference mapping | Fig. 3P–T, Fig. 5B, Fig. S9 |
| `trajectory_analysis/` | Monocle 3 pseudotime (`monocle_NSC.R`), CytoTRACE2 potency scoring, and Fig. 5 regional-label visualization (`plot_cytotrace.R`) | Fig. 2A–C, Fig. 4A–B, Fig. 5A–H |
| `atac.R`, `atac/` | Paired chicken snATAC-seq processing (Signac), differential accessibility peaks, and locus coverage plots | Fig. 4A–D |
| `scenic/`, `plot.R`, `plot_boxplot.R` | pycisTopic + SCENIC+ candidate eGRN construction and plotting (`chicken_NSC_AUC_score_df_with_meta.tsv`, `mean_by_celltype_*.tsv`) | Fig. 4E–F, Fig. S10D |
| `human_chicken_NSC-2_1.R`, `samap-NSC_*.py` | Chicken–human joint CCA embedding, SAMap alignment, and shared-gene / TF correlation heatmaps | Fig. 6, Fig. S10, Note 4 |
| `validation/` | Revision validation scripts and summary CSVs: NB doublet & single-gene co-detection QC (`01`), Fig. 5 individual/hemisphere checks (`02`), mature excitatory baseline & marker/random-50 ablation (`03`), budgerigar BH-FDR + library-level paired tests (`04`), and chicken eGRN 24-test BH-FDR + per-sample consistency (`05`) | SI Notes 5–7 (Tables 5A–7C) |

---

## Reproducible Local Verification (No Large RDS Required)

The repository includes the processed chicken eGRN score table (`chicken_NSC_AUC_score_df_with_meta.tsv`) and summary matrices (`mean_by_celltype_*.tsv`), allowing immediate local reproduction of:

```bash
# 1. Recompute Fig. 4F 24-test BH-FDR/Bonferroni and per-sample medians (SI Note 7, Tables 7B-7C)
python3 validation/05_Fig4F_chicken_egrn_fdr_persample.py

# 2. Reproduce Fig. 4E / Fig. S10D heatmaps and Fig. 4F boxplots (requires R + pheatmap, ggplot2, ggpubr, patchwork)
Rscript plot.R
Rscript plot_boxplot.R
```

All other scripts operate on the single-nucleus Seurat / AnnData objects generated from the deposited sequencing datasets.

---

## Data Availability

- **Magpie (*Pica serica*) snRNA-seq**: NCBI BioProject `PRJNA1579257` (aligned to *Corvus cornix* `GCF_000738735.6`).
- **Chicken multiome**: Hecker et al. (2025), GEO `GSE262321`.
- **Published avian and human atlases**: Zaremba et al. (2025), Chen et al. (2025), Shan et al. (2025), Hu et al. (2026), and Disouky et al. (2026).

## Software Requirements

- **R** (≥ 4.2): `Seurat`, `Signac`, `DoubletFinder`, `Monocle3`, `CytoTRACE2`, `hdWGCNA`, `WGCNA`, `UCell`, `dplyr`, `tidyr`, `ggplot2`, `ggpubr`, `patchwork`, `pheatmap`.
- **Python** (≥ 3.9): `scanpy`, `samap`, `pycisTopic`, `scenicplus`, `numpy`, `pandas`.
