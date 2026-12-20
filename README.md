# Conserved Neurogenic States and Regionally Patterned Immature Neurons Across the Avian Pallium

Analysis code and processed summary matrices accompanying the manuscript:

> **Conserved neurogenic states generate regionally patterned immature neurons across the avian pallium**  
> Hongcheng Shan, Kezhen Zhu, Yuhuan Mou, Lirong Hu, Jingyi Xie, Duoyuan Chen, Zhenkun Zhuang, Mengzhu Wang, Yiwei Cao, Shirui Wang, Mingshan Wang\*, and Yongjie Wu\*

---

## Repository Organization

| Path | Description | Manuscript Figures / SI |
|---|---|---|
| `magpie_annotation/` | Magpie (*Pica serica*) snRNA-seq preprocessing (`data_preprocessing.py`, `data_prepare.R`), per-library DoubletFinder filtering (`doubletfinder.R`), RPCA integration (`pica_serica_recluster.R`), and annotation (`pica_serica_anno.R`, `magpie_counts_by_library.csv`) | Fig. 1, Fig. S1, Table S1f, Note 1 |
| `neurogenesis_annotation/` | Cross-species CCA integration (chicken, zebra finch, magpie) of astroglial/ependymal, oligodendrocyte-lineage, and excitatory compartments (`integrate_*.R`, `anno_*.R`, `Dev_Ast_recluster.R`) | Fig. 1F, Fig. 2, Fig. S2–S5 |
| `hdWGCNA/` | State-specific gene coexpression network analysis for NSC, aNSC, NB, and IMNs (`hdWGCNA_split-*.R`) | Fig. 2H–M, Fig. S6, Tables S4g–j |
| `budgerigar_annotation/` | Reanalysis of the budgerigar developmental telencephalon atlas and cross-species signature scoring (`budgerigar_annotation.R`) | Fig. 3J–O, Fig. S8, Note 3 |
| `spatial_analysis/` | Chicken spatial transcriptomics signature scoring (Scanpy) and RCTD embryonic reference mapping (`spatial_niche.py`) | Fig. 3P–T, Fig. 5B, Fig. S9 |
| `trajectory_analysis/` | Monocle 3 pseudotime (`monocle_NSC.R`), CytoTRACE2 developmental potential (`cytotrace2.R`), and Fig. 5 regional-label visualization (`plot_cytotrace.R`) | Fig. 2A–C, Fig. 4A–B, Fig. 5A–H |
| `atac.R`, `atac/` | Paired chicken snATAC-seq analysis (Signac), differential peaks, and locus coverage plots | Fig. 4A–D |
| `scenic/`, `plot.R`, `plot_boxplot.R` | pycisTopic and SCENIC+ candidate eGRN inference (`scenic/SCENIC_README.md`) and Fig. 4E–F / Fig. S10D plotting | Fig. 4E–F, Fig. S10D |
| `human_chicken_NSC-2_1.R`, `samap-NSC_*.py` | Chicken–human joint CCA embedding, SAMap alignment, and shared-gene / TF correlation heatmaps | Fig. 6, Fig. S10, Note 4 |
| `validation/` | Validation scripts and summary outputs for SI Notes 5–7: magpie NB doublet and single-gene co-detection QC (`01`), Fig. 5 individual/hemisphere summaries (`02`), mature excitatory baseline and feature-ablation controls (`03`, `03b`), budgerigar BH-FDR and library-level paired tests (`04`), and chicken eGRN BH-FDR and per-sample consistency (`05`) | SI Notes 5–7 (Tables 5A–7C) |

---

## Immediate Local Reproduction (No Large RDS Files Required)

The repository includes the processed chicken candidate eGRN score tables (`chicken_NSC_AUC_score_df_with_meta.tsv` and `mean_by_celltype_*.tsv`; original file names retained to match `plot.R` and `plot_boxplot.R`) and validation summary tables under `validation/results/`.

```bash
# 1. Recompute Fig. 4F 24-test BH-FDR/Bonferroni statistics and per-sample medians (SI Note 7, Tables 7B–7C)
python3 validation/05_Fig4F_chicken_egrn_fdr_persample.py

# 2. Reproduce Fig. 4E / Fig. S10D heatmaps and Fig. 4F boxplots (R: pheatmap, ggplot2, dplyr, data.table, ggpubr, patchwork)
Rscript plot.R
Rscript plot_boxplot.R
```

All upstream preprocessing, integration, and label-transfer scripts operate on the Seurat / AnnData objects constructed from the raw and processed datasets listed below.

---

## Data Availability

- **Magpie (*Pica serica*) snRNA-seq**: NCBI BioProject `PRJNA1579257` (aligned to *Corvus cornix* assembly `GCF_000738735.6`).
- **Chicken multiome**: Hecker et al. (2025), GEO `GSE262321`.
- **Published avian and human datasets**: Zaremba et al. (2025), Chen et al. (2025), Shan et al. (2025), Hu et al. (2026), and Disouky et al. (2026).
- **Supplementary tables (Dataset S1)**: `Supplementary_Tables_S1-S5.xlsx` (Tables S1–S5, including magpie library QC in Tables S1a–f and budgerigar MiP-seq probe targets and sequences in Tables S5a–b).

## Software Requirements

- **R (≥ 4.2)**: `Seurat`, `Signac`, `DoubletFinder`, `Monocle3`, `CytoTRACE2`, `hdWGCNA`, `WGCNA`, `UCell`, `dplyr`, `tidyr`, `ggplot2`, `ggpubr`, `patchwork`, `pheatmap`.
- **Python (≥ 3.9)**: `scanpy`, `samap`, `pycisTopic`, `scenicplus`, `numpy`, `pandas`.

## License

MIT License (see [LICENSE](LICENSE)).
