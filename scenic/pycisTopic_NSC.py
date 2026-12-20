#!/usr/bin/env python3

from pathlib import Path
import scanpy as sc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
import anndata as ad
from pycisTopic.lda_models import run_cgs_models

adata_atac = sc.read_h5ad("/data/work/scenic/atac/adata_atac_backup.h5ad")

meta = pd.read_csv("/data/work/scenic/celltype_final.csv")
meta.head()

meta = meta.set_index("cell")
common_cells_atac = adata_atac.obs_names.intersection(meta.index)
adata_atac.obs["celltype_final"] = None
adata_atac.obs.loc[common_cells_atac, "celltype_final"] = meta.loc[common_cells_atac, "celltype_final"]

cells_keep = ["NSC", "aNSC", "neuroblast","EXC_GLU-8"]

adata_atac_sub = adata_atac[
    adata_atac.obs["celltype_final"].isin(cells_keep)
].copy()

peak_counts = np.array((adata_atac_sub.X > 0).sum(axis=0)).flatten()

keep = peak_counts > 50

adata_atac_sub = adata_atac_sub[:, keep]

adata_atac_sub

from scipy.sparse import csr_matrix
import anndata as ad

adata_atac2 = ad.AnnData(
    X=csr_matrix(adata_atac_sub.X),
    obs=adata_atac_sub.obs.copy(),
    var=adata_atac_sub.var.copy()
)

matrix = adata_atac2.X.T

print(type(matrix))
print(matrix.dtype)

from scipy.sparse import csr_matrix

matrix = matrix.tocsr()

matrix = matrix.astype("int32")

adata_atac_sub

from pycisTopic.cistopic_class import create_cistopic_object

cistopic_obj = create_cistopic_object(
    fragment_matrix=matrix,
    cell_names=adata_atac_sub.obs_names,
    region_names=adata_atac_sub.var_names,
    project="chicken_brain"
)

from scenic_runtime import normalize_cell_name
metadata_by_barcode = adata_atac_sub.obs.copy()
metadata_by_barcode.index = [normalize_cell_name(x) for x in metadata_by_barcode.index]
normalized_barcodes = [normalize_cell_name(x) for x in cistopic_obj.cell_names]
if not metadata_by_barcode.index.is_unique:
    raise ValueError("Input cell annotations have duplicate normalized barcodes.")
matched_metadata = metadata_by_barcode.loc[normalized_barcodes].copy()
matched_metadata.index = cistopic_obj.cell_data.index
for column in matched_metadata.columns:
    cistopic_obj.cell_data[column] = matched_metadata[column]

from pycisTopic.lda_models import run_cgs_models

import ray
ray.shutdown()

models = run_cgs_models(
    cistopic_obj,
    n_topics=[20, 30, 40],
    n_cpu=8,
    n_iter=500
)

from pycisTopic.lda_models import evaluate_models

metrics = evaluate_models(models)
metrics

best_model = models[1]

cistopic_obj.add_LDA_model(best_model)

cell_topic = cistopic_obj.selected_model.cell_topic
region_topic = cistopic_obj.selected_model.topic_region

cistopic_obj

from pycisTopic.clust_vis import run_umap

run_umap(cistopic_obj, target="cell")

print(cistopic_obj.projections.keys())

from pycisTopic.clust_vis import (
    find_clusters,
    run_umap,
    run_tsne,
    plot_metadata,
    plot_topic,
    cell_topic_heatmap
)

find_clusters(
    cistopic_obj,
    target  = 'cell',
    k = 10,
    res = [0.6, 1.2, 3],
    prefix = 'pycisTopic_',
    scale = True,
    split_pattern = '-'
)

from pycisTopic.topic_binarization import binarize_topics

region_bin_topics_otsu = binarize_topics(
    cistopic_obj,
    method="otsu",
    plot=False
)

import pyranges as pr
import pandas as pd

def region_names_to_pyranges(region_df):

    region_list = region_df.index.tolist()

    chrom = []
    start = []
    end = []

    for r in region_list:
        c, pos = r.split(":")
        s, e = pos.split("-")

        chrom.append(c)
        start.append(int(s))
        end.append(int(e))

    df = pd.DataFrame({
        "Chromosome": chrom,
        "Start": start,
        "End": end
    })

    return pr.PyRanges(df)

region_sets_fixed = {
    k: region_names_to_pyranges(v)
    for k, v in region_bin_topics_otsu.items()
}

print("number of region sets:", len(region_sets_fixed))
for k, v in list(region_sets_fixed.items())[:30]:
    print(k, len(v))

plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['pycisTopic_leiden_10_0.6', 'pycisTopic_leiden_10_1.2', 'pycisTopic_leiden_10_3'],
    target='cell', num_columns=3,
    text_size=10,
    dot_size=5)

import dill

Path("/data/work/scenic").mkdir(parents=True, exist_ok=True)

with open("/data/work/scenic/cistopic_hecker_NSC.pkl", "wb") as f:
    dill.dump(cistopic_obj, f)
