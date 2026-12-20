# Chicken Candidate eGRN (pycisTopic & SCENIC+) Workflow

Run these steps from the repository root with the paired chicken multiome RNA/ATAC inputs (Hecker et al., 2025; GEO `GSE262321`), GRCg6a release-108 GTF annotations, and custom chicken motif ranking/score feather databases.

## Step-by-Step Execution

```bash
python3 scenic/pycisTopic_NSC.py
python3 scenic/scenicplus_hecker-NSC.py --prepare-only
python3 scenic/run_scenic_NSC.py --exploratory
```

1. **`pycisTopic_NSC.py`**: Subsets the chicken multiome ATAC matrix to `NSC`, `aNSC`, `neuroblast`, and `EXC_GLU-8` (immature neurons), retains peaks detected in >50 nuclei, fits LDA topic models (20, 30, and 40 topics; 500 iterations), and carries forward the 30-topic model (`models[1]`).
2. **`scenicplus_hecker-NSC.py --prepare-only`**: Performs pycisTarget motif enrichment (`chicken_NSC_db` feather databases, `v10nr_clust`) and builds `scplus_obj.pkl`.
3. **`run_scenic_NSC.py --exploratory`**: Combines motif-supported enhancer regions with gradient-boosted TF–gene and positively correlated region–gene associations (Spearman rho > 0) to assemble candidate eGRNs and export within-set top-10% rank-fraction scores (`filtered_AUCell_top_0_1` branch).

## Notes

- Output file names retain historical `AUC` naming conventions from the original pipeline; the reported metric in Fig. 4E–F is the within-set rank fraction of candidate targets ranking in the top `max(1, floor(0.10 * m))` expressed targets per nucleus, as detailed in *SI Appendix* Materials and Methods.
- `scenic/gtf_galGal6.R` exports gene intervals from the GRCg6a GTF for use by `atac.R`.
- Keep `scenic_runtime.py`, `chicken_human_TF_list.py`, and `chicken_tfs.txt` together inside `scenic/`.
