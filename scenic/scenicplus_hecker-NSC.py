#!/usr/bin/env python3

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--prepare-only", action="store_true")
prepare_only = parser.parse_args().prepare_only

from scenic_runtime import (
    normalize_cistopic_names, load_menr_result,
    prepare_custom_search_space, ensure_grouping_columns, ensure_original_tf_file,
)
from chicken_human_TF_list import OUT_TF
import os
import glob
import dill
import scanpy as sc

from pycisTopic.topic_binarization import binarize_topics
from scenicplus.wrappers.run_pycistarget import run_pycistarget
from scenicplus.scenicplus_class import create_SCENICPLUS_object
from scenicplus.wrappers.run_scenicplus import run_scenicplus

import scenicplus
print(scenicplus.__version__)

RNA_H5AD = "/data/input/Files/data_transfer/shanhongcheng/NB2026040909443639505958/hecker_NSC_lineage.h5ad"
CISTOPIC_PKL = "/data/work/scenic/cistopic_hecker_NSC.pkl"
CTX_DB = "/data/work/scenic/chicken_custom_db/final/chicken_NSC_db.regions_vs_motifs.rankings.feather"
DEM_DB = "/data/work/scenic/chicken_custom_db/final/chicken_NSC_db.regions_vs_motifs.scores.feather"
INTER_DIR = "/data/work/scenic/scenicplus_hecker_NSC"
OUT_DIR = "/data/work/scenic/scenicplus_results"

os.makedirs(INTER_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

adata_rna = sc.read_h5ad(RNA_H5AD)
with open(CISTOPIC_PKL, "rb") as f:
    cistopic_obj = dill.load(f)

normalize_cistopic_names(cistopic_obj)

cistopic_obj.cell_names = [
    x.replace("___chicken_brain", "")
    for x in cistopic_obj.cell_names
]

print(adata_rna.obs_names[:5])
print(cistopic_obj.cell_names[:5])

common_cells = sorted(set(adata_rna.obs_names) & set(cistopic_obj.cell_names))
print(f"RNA cells  : {adata_rna.n_obs}")
print(f"ATAC cells : {len(cistopic_obj.cell_names)}")
print(f"Common     : {len(common_cells)}")

if not common_cells:
    raise ValueError("RNA and ATAC have no matching cell barcodes after the original normalization.")
adata_rna = adata_rna[common_cells].copy()

region_bin_topics_otsu = binarize_topics(
    cistopic_obj,
    method="otsu",
    plot=False
)

with open(f"{INTER_DIR}/region_bin_topics_otsu.pkl", "wb") as f:
    dill.dump(region_bin_topics_otsu, f)

tbls = glob.glob("/data/work/scenic/v10nr_clust_public/snapshots/motifs-v10-nr.hgnc-m0.00001-o0.0.tbl", recursive=True)
print("Candidate motif annotation files:")
for t in tbls[:20]:
    print(t)

list(region_bin_topics_otsu.items())[0]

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


def fix_chr(pr_obj):
    df = pr_obj.df.copy()
    df["Chromosome"] = df["Chromosome"].str.replace("chr", "")
    return pr.PyRanges(df)

region_sets_fixed2 = {
    k: fix_chr(v)
    for k, v in region_sets_fixed.items()
}

from ctxcore.rnkdb import FeatherRankingDatabase

db = FeatherRankingDatabase(CTX_DB, name="test_db")
print(db.genes[:10])

print(list(cistopic_obj.region_names)[:10])
print(db.genes[:10])
print(region_sets_fixed2["Topic1"].head())

print("number of region sets:", len(region_sets_fixed2))
for k, v in list(region_sets_fixed2.items())[:30]:
    print(k, len(v))

print("len(cistopic_obj.cell_names):", len(cistopic_obj.cell_names))
print("len(selected_model.cell_topic.columns):", len(cistopic_obj.selected_model.cell_topic.columns))

print("cell_names head:")
print(cistopic_obj.cell_names[:5])

print("cell_topic columns head:")
print(cistopic_obj.selected_model.cell_topic.columns[:5].tolist())

print("overlap:",
      len(set(cistopic_obj.cell_names) & set(cistopic_obj.selected_model.cell_topic.columns)))


def rename_cell(x):
    return x.replace("___chicken_brain", "")

cistopic_obj.cell_names = [rename_cell(x) for x in cistopic_obj.cell_names]

cistopic_obj.selected_model.cell_topic.columns = [
    rename_cell(x) for x in cistopic_obj.selected_model.cell_topic.columns
]

if hasattr(cistopic_obj, "cell_data") and cistopic_obj.cell_data is not None:
    cistopic_obj.cell_data.index = [
        rename_cell(x) for x in cistopic_obj.cell_data.index
    ]

print("overlap:",
      len(set(cistopic_obj.cell_names) & set(cistopic_obj.selected_model.cell_topic.columns)))
print("all matched:",
      set(cistopic_obj.cell_names) == set(cistopic_obj.selected_model.cell_topic.columns))

import re

def normalize_cell_name(x):
    x = str(x)

    x = re.sub(r"_+chicken_brain$", "", x)

    x = re.sub(r"_+$", "", x)
    return x

cistopic_obj.cell_names = [normalize_cell_name(x) for x in cistopic_obj.cell_names]

cistopic_obj.selected_model.cell_topic.columns = [
    normalize_cell_name(x) for x in cistopic_obj.selected_model.cell_topic.columns
]

if hasattr(cistopic_obj, "cell_data") and cistopic_obj.cell_data is not None:
    cistopic_obj.cell_data.index = [
        normalize_cell_name(x) for x in cistopic_obj.cell_data.index
    ]

print("cell_names head:")
print(cistopic_obj.cell_names[:5])

print("cell_topic columns head:")
print(cistopic_obj.selected_model.cell_topic.columns[:5].tolist())

print("overlap:",
      len(set(cistopic_obj.cell_names) & set(cistopic_obj.selected_model.cell_topic.columns)))
print("all matched:",
      set(cistopic_obj.cell_names) == set(cistopic_obj.selected_model.cell_topic.columns))

print("cell_names example:")
print(cistopic_obj.cell_names[:3])

print("\ncell_data index example:")
if hasattr(cistopic_obj, "cell_data") and cistopic_obj.cell_data is not None:
    print(cistopic_obj.cell_data.index[:3].tolist())

print("\nselected_model.cell_topic columns example:")
print(cistopic_obj.selected_model.cell_topic.columns[:3].tolist())

print("\ncell projections:")
if hasattr(cistopic_obj, "projections") and "cell" in cistopic_obj.projections:
    for k, v in cistopic_obj.projections["cell"].items():
        print(k, v.index[:3].tolist())

import re
import pandas as pd

def normalize_cell_name(x):
    x = str(x)
    x = re.sub(r"_+chicken_brain$", "", x)
    x = re.sub(r"_+$", "", x)
    return x

cistopic_obj.cell_names = [normalize_cell_name(x) for x in cistopic_obj.cell_names]

cistopic_obj.selected_model.cell_topic.columns = [
    normalize_cell_name(x) for x in cistopic_obj.selected_model.cell_topic.columns
]

if hasattr(cistopic_obj, "cell_data") and cistopic_obj.cell_data is not None:
    cistopic_obj.cell_data.index = [
        normalize_cell_name(x) for x in cistopic_obj.cell_data.index
    ]

if hasattr(cistopic_obj, "projections") and cistopic_obj.projections is not None:
    if "cell" in cistopic_obj.projections:
        for k in cistopic_obj.projections["cell"].keys():
            df = cistopic_obj.projections["cell"][k]
            df.index = [normalize_cell_name(x) for x in df.index]
            cistopic_obj.projections["cell"][k] = df

for attr in dir(cistopic_obj):
    if attr.startswith("_"):
        continue
    try:
        obj = getattr(cistopic_obj, attr)
        if isinstance(obj, pd.DataFrame):
            if len(obj.index) == len(cistopic_obj.cell_names):
                overlap = len(set(obj.index) & set(cistopic_obj.cell_names))
                if overlap > 0:
                    obj.index = [normalize_cell_name(x) for x in obj.index]
                    setattr(cistopic_obj, attr, obj)
    except Exception:
        pass

print("cell_names vs cell_topic:",
      set(cistopic_obj.cell_names) == set(cistopic_obj.selected_model.cell_topic.columns))

if hasattr(cistopic_obj, "projections") and "cell" in cistopic_obj.projections:
    for k, v in cistopic_obj.projections["cell"].items():
        print(
            k,
            "matched:",
            set(cistopic_obj.cell_names) == set(v.index),
            "overlap:",
            len(set(cistopic_obj.cell_names) & set(v.index))
        )

print(set(cistopic_obj.cell_names) == set(cistopic_obj.selected_model.cell_topic.columns))

if hasattr(cistopic_obj, "cell_data") and cistopic_obj.cell_data is not None:
    print(set(cistopic_obj.cell_names) == set(cistopic_obj.cell_data.index))

if hasattr(cistopic_obj, "projections") and "cell" in cistopic_obj.projections:
    for k, v in cistopic_obj.projections["cell"].items():
        print(k, set(cistopic_obj.cell_names) == set(v.index))

import dill
import pandas as pd
import pyranges as pr

GTF_PATH = "/data/work/scenic/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf"

gtf = pr.read_gtf(GTF_PATH)
genes = gtf[gtf.Feature == "gene"].df.copy()

gene_col = None
for c in ["gene_name", "gene", "Name"]:
    if c in genes.columns:
        gene_col = c
        break

if gene_col is None:
    raise ValueError(f"No gene_name-like column was found in the GTF. Current columns: {list(genes.columns)}")

genes["Gene"] = genes[gene_col].astype(str)

if "gene_biotype" in genes.columns:
    genes["Transcript_type"] = genes["gene_biotype"].astype(str)
elif "gene_type" in genes.columns:
    genes["Transcript_type"] = genes["gene_type"].astype(str)
else:
    genes["Transcript_type"] = "unknown"

genes["Strand"] = genes["Strand"].map({"+": 1, "-": -1}).fillna(1).astype(int)

region_has_chr = str(list(region_sets_fixed2.values())[0].df["Chromosome"].iloc[0]).startswith("chr")

genes["Chromosome"] = genes["Chromosome"].astype(str)
if not region_has_chr:
    genes["Chromosome"] = genes["Chromosome"].str.replace("^chr", "", regex=True)

custom_annot = genes[["Chromosome", "Start", "Strand", "Gene", "Transcript_type"]].copy()

from ctxcore.rnkdb import FeatherRankingDatabase
import dill

CTX_DB = "/data/work/scenic/chicken_custom_db/final/chicken_NSC_db.regions_vs_motifs.rankings.feather"

db = FeatherRankingDatabase(CTX_DB, name="hecker_NSC_db")

with open("/data/work/scenic/cistopic_hecker_NSC.pkl", "rb") as f:
    cistopic_obj = dill.load(f)
normalize_cistopic_names(cistopic_obj)

db_regions = set(db.genes)
ct_regions = set(cistopic_obj.region_names)

print("=== Before normalization ===")
print("DB regions:", len(db_regions))
print("cisTopic regions:", len(ct_regions))
print("Exact overlap:", len(db_regions & ct_regions))

print("DB example:", list(sorted(db_regions))[:5])
print("cisTopic example:", list(sorted(ct_regions))[:5])

ct_regions_no_chr = set(r.replace("chr", "", 1) if r.startswith("chr") else r for r in cistopic_obj.region_names)

print("\n=== After removing chr from cisTopic ===")
print("Normalized cisTopic regions:", len(ct_regions_no_chr))
print("Overlap:", len(db_regions & ct_regions_no_chr))

overlap_regions = sorted(db_regions & ct_regions_no_chr)
print("Overlap example:", overlap_regions[:10])

motif_annotation_fname = "/data/work/scenic/v10nr_clust_public/snapshots/motifs-v10-nr.chicken-m0.00001-o0.0.tbl"

menr = run_pycistarget(
    region_sets=region_sets_fixed2,
    species="custom",
    custom_annot=custom_annot,
    save_path=f"{INTER_DIR}/menr",
    ctx_db_path=CTX_DB,
    dem_db_path=DEM_DB,
    path_to_motif_annotations=motif_annotation_fname,
    run_without_promoters=False,
    save_partial=True,
    annotation_version="v10nr_clust"
)

menr = load_menr_result(menr, f"{INTER_DIR}/menr", dill.load)

with open(f"{INTER_DIR}/menr.pkl", "wb") as f:
    dill.dump(menr, f)

import os
import dill

MENR_DIR = "/data/work/scenic/scenicplus_hecker_NSC/menr"
OUT_PKL = "/data/work/scenic/scenicplus_hecker_NSC/menr_rebuilt.pkl"

menr = {}

for fn in sorted(os.listdir(MENR_DIR)):
    if not fn.endswith(".pkl") or not fn.startswith(("CTX_", "DEM_")):
        continue
    fp = os.path.join(MENR_DIR, fn)
    key = fn[:-4]

    with open(fp, "rb") as f:
        obj = dill.load(f)

    menr[key] = obj
    print(key, type(obj))

print("n keys:", len(menr))
print("first 10 keys:", list(menr.keys())[:10])

with open(OUT_PKL, "wb") as f:
    dill.dump(menr, f)

print("saved:", OUT_PKL)

with open("/data/work/scenic/scenicplus_hecker_NSC/menr_rebuilt.pkl", "rb") as f:
    menr = dill.load(f)

scplus_obj = create_SCENICPLUS_object(
    GEX_anndata=adata_rna,
    cisTopic_obj=cistopic_obj,
    menr=menr,
    bc_transform_func=lambda x: x
)

with open(f"{INTER_DIR}/scplus_obj.pkl", "wb") as f:
    dill.dump(scplus_obj, f)

if prepare_only:
    print("Prepared scplus_obj.pkl and menr_rebuilt.pkl. No wrapper run requested.")
    raise SystemExit(0)

ensure_original_tf_file(OUT_TF)
prepare_custom_search_space(scplus_obj)
ensure_grouping_columns(scplus_obj, ["GEX", "ACC"])

run_scenicplus(
    scplus_obj=scplus_obj,
    variable=["GEX", "ACC"],
    species=None,
    assembly=None,
    tf_file=OUT_TF,
    save_path=OUT_DIR,
    n_cpu=16
)

with open(f"{OUT_DIR}/wrapper_scplus_obj.pkl", "wb") as f:
    dill.dump(scplus_obj, f)

print("Done.")
