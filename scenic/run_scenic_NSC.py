#!/usr/bin/env python3

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--exploratory", action="store_true")
exploratory = parser.parse_args().exploratory

from scenic_runtime import (
    iter_tf_regions, regulon_records, ensure_grouping_columns, require_nonempty,
    ensure_original_tf_file,
)
import os
import glob
import dill
import scanpy as sc

from pycisTopic.topic_binarization import binarize_topics
from scenicplus.wrappers.run_pycistarget import run_pycistarget
from scenicplus.scenicplus_class import create_SCENICPLUS_object
from scenicplus.wrappers.run_scenicplus import run_scenicplus

import os
import dill
import pandas as pd
import pyranges as pr

from scenicplus.enhancer_to_gene import get_search_space
from scenicplus.wrappers.run_scenicplus import run_scenicplus

INPUT_PKL = "/data/work/scenic/scenicplus_hecker_NSC/scplus_obj.pkl"
GTF_PATH = "/data/work/scenic/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf"
FAI_PATH = "/data/work/scenic/Gallus_gallus.GRCg6a.fa.fai"
TF_FILE = "/data/work/scenic/chicken_tfs.txt"
OUT_DIR = "/data/work/scenic/scenicplus_results"

def result_path(path):
    if not exploratory:
        return path
    directory = os.path.join(OUT_DIR, "exploratory")
    os.makedirs(directory, exist_ok=True)
    return os.path.join(directory, os.path.basename(path))

ensure_original_tf_file(TF_FILE)
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs("/data/work/tmp_ray", exist_ok=True)
os.makedirs("/data/work/tmp_ray2", exist_ok=True)

with open(INPUT_PKL, "rb") as f:
    scplus_obj = dill.load(f)

print("scplus first 5 region_names:")
print(scplus_obj.region_names[:5])

region_has_chr = any(str(r).split(":")[0].startswith("chr") for r in scplus_obj.region_names[:100])
print("region_has_chr:", region_has_chr)

def normalize_chrom_style(series, want_chr=True):
    s = pd.Series(series).astype(str).str.replace("^chr", "", regex=True)
    if want_chr:
        s = "chr" + s
    return s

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

genes["Strand"] = genes["Strand"].astype(str)

genes["Chromosome"] = normalize_chrom_style(genes["Chromosome"], want_chr=region_has_chr)

genes["Transcription_Start_Site"] = genes["Start"].astype(int)
genes.loc[genes["Strand"] == "-", "Transcription_Start_Site"] = genes.loc[
    genes["Strand"] == "-", "End"
].astype(int)

annot_df = genes[
    [
        "Chromosome",
        "Start",
        "End",
        "Strand",
        "Gene",
        "Transcript_type",
        "Transcription_Start_Site",
    ]
].copy()

annot_df["Start"] = annot_df["Start"].astype(int)
annot_df["End"] = annot_df["End"].astype(int)
annot_df["Transcription_Start_Site"] = annot_df["Transcription_Start_Site"].astype(int)

pr_annot = pr.PyRanges(annot_df)

chromsizes = pd.read_csv(
    FAI_PATH,
    sep="\t",
    header=None,
    usecols=[0, 1],
    names=["Chromosome", "End"]
)
chromsizes["Start"] = 0

chromsizes["Chromosome"] = normalize_chrom_style(chromsizes["Chromosome"], want_chr=region_has_chr)
chromsizes["Start"] = chromsizes["Start"].astype(int)
chromsizes["End"] = chromsizes["End"].astype(int)

pr_chromsizes = pr.PyRanges(chromsizes[["Chromosome", "Start", "End"]].copy())


def region_names_to_pr(region_names):
    chrom, start, end = [], [], []
    for r in region_names:
        c, pos = str(r).split(":")
        s, e = pos.split("-")
        chrom.append(c)
        start.append(int(s))
        end.append(int(e))
    return pr.PyRanges(pd.DataFrame({
        "Chromosome": chrom,
        "Start": start,
        "End": end
    }))

pr_regions = region_names_to_pr(scplus_obj.region_names)

region_chroms = sorted({str(r).split(":")[0] for r in scplus_obj.region_names})
annot_chroms = sorted(set(pr_annot.df["Chromosome"].astype(str)))
chromsize_chroms = sorted(set(pr_chromsizes.df["Chromosome"].astype(str)))

print("region chroms (first 20):", region_chroms[:20])
print("annot chroms (first 20):", annot_chroms[:20])
print("chromsizes chroms (first 20):", chromsize_chroms[:20])

print("region ∩ annot:", len(set(region_chroms) & set(annot_chroms)))
print("region ∩ chromsizes:", len(set(region_chroms) & set(chromsize_chroms)))

ov = pr_regions.join(pr_annot)
print("region-annot overlaps:", len(ov))

if len(ov) == 0:
    raise ValueError("pr_regions and pr_annot still do not overlap. Check the genome version and whether the GTF/FAI matches the peak coordinates.")

print("X_EXP shape:", scplus_obj.X_EXP.shape)
print("n gene_names:", len(scplus_obj.gene_names))
print(sorted(scplus_obj.uns.keys()))

import dill
import numpy as np
from scipy import sparse

from scenicplus.cistromes import merge_cistromes
from scenicplus.enhancer_to_gene import calculate_regions_to_genes_relationships
from scenicplus.TF_to_gene import calculate_TFs_to_genes_relationships
from scenicplus.grn_builder.gsea_approach import build_grn
from scenicplus.utils import format_egrns

scplus_obj.uns.pop("search_space", None)

get_search_space(
    SCENICPLUS_obj=scplus_obj,
    species=None,
    assembly=None,
    pr_annot=pr_annot,
    pr_chromsizes=pr_chromsizes,
    biomart_host=None,
    inplace=True,
    key_added="search_space"
)

print("search_space" in scplus_obj.uns)
print(scplus_obj.uns["search_space"].head())

print(sorted(scplus_obj.uns.keys()))

for k in [
    "Cistromes",
    "region_to_gene",
    "TF2G_adj",
    "eRegulons",
    "eRegulon_metadata",
    "eRegulon_signatures"
]:
    scplus_obj.uns.pop(k, None)

merge_cistromes(scplus_obj)
print("Cistromes" in scplus_obj.uns)
print(scplus_obj.uns["Cistromes"].keys())

calculate_regions_to_genes_relationships(
    SCENICPLUS_obj=scplus_obj,
    search_space_key="search_space",
    mask_expr_dropout=False,
    importance_scoring_method="GBM",
    correlation_scoring_method="SR",
    ray_n_cpu=16,
    _temp_dir="/data/work/tmp_ray",
    key_added="region_to_gene",
    inplace=True
)
print("region_to_gene" in scplus_obj.uns)
print(len(scplus_obj.uns["region_to_gene"]))

if sparse.issparse(scplus_obj.X_EXP):
    scplus_obj.X_EXP = scplus_obj.X_EXP.toarray().astype(np.float32)
else:
    scplus_obj.X_EXP = np.asarray(scplus_obj.X_EXP, dtype=np.float32)

calculate_TFs_to_genes_relationships(
    scplus_obj=scplus_obj,
    tf_file=TF_FILE,
    method="GBM",
    ray_n_cpu=16,
    _temp_dir="/data/work/tmp_ray2",
    key="TF2G_adj"
)
print("TF2G_adj" in scplus_obj.uns)
print(len(scplus_obj.uns["TF2G_adj"]))

print(sorted(scplus_obj.uns.keys()))

import dill
import os

SAVE_PKL = result_path("/data/work/scenic/scplus_NSC_after_r2g.pkl")
os.makedirs(os.path.dirname(SAVE_PKL), exist_ok=True)

with open(SAVE_PKL, "wb") as f:
    dill.dump(scplus_obj, f)

print("saved:", SAVE_PKL)
print(sorted(scplus_obj.uns.keys()))

import dill
import numpy as np
from scipy import sparse
from scenicplus.TF_to_gene import calculate_TFs_to_genes_relationships

LOAD_PKL = result_path("/data/work/scenic/scplus_NSC_after_r2g.pkl")
TF_FILE = "/data/work/scenic/chicken_tfs.txt"
TMP_DIR = "/data/work/tmp_ray2"

with open(LOAD_PKL, "rb") as f:
    scplus_obj = dill.load(f)

print(sorted(scplus_obj.uns.keys()))

scplus_obj.uns.pop("TF2G_adj", None)

if sparse.issparse(scplus_obj.X_EXP):
    scplus_obj.X_EXP = scplus_obj.X_EXP.toarray().astype(np.float32)
else:
    scplus_obj.X_EXP = np.asarray(scplus_obj.X_EXP, dtype=np.float32)

print(scplus_obj.X_EXP.shape)
print(len(scplus_obj.gene_names))

calculate_TFs_to_genes_relationships(
    scplus_obj=scplus_obj,
    tf_file=TF_FILE,
    method="GBM",
     ray_n_cpu=None,
    key="TF2G_adj"
)

print("TF2G_adj" in scplus_obj.uns)
print(len(scplus_obj.uns["TF2G_adj"]) if "TF2G_adj" in scplus_obj.uns else "no TF2G_adj")

build_grn(
    SCENICPLUS_obj=scplus_obj,
    adj_key="TF2G_adj",
    cistromes_key="Unfiltered",
    region_to_gene_key="region_to_gene",
    order_regions_to_genes_by="importance",
    order_TFs_to_genes_by="importance",
    gsea_n_perm=1000,
    quantiles=(0.5, 0.7, 0.9),
    top_n_regionTogenes_per_gene=(5, 10, 15, 30),
    top_n_regionTogenes_per_region=(),
    min_regions_per_gene=0,
    rho_dichotomize_tf2g=True,
    rho_dichotomize_r2g=True,
    rho_dichotomize_eregulon=True,
    keep_only_activating=False,
    rho_threshold=0.0,
    NES_thr=0,
    adj_pval_thr=1,
    min_target_genes=1,
    inplace=True,
    key_added="eRegulons",
    ray_n_cpu=16,
    merge_eRegulons=True,
    keep_extended_motif_annot=False,
    disable_tqdm=False
)

print("eRegulons" in scplus_obj.uns)
print(len(scplus_obj.uns["eRegulons"]) if "eRegulons" in scplus_obj.uns else 0)

if exploratory:
    print("Exploratory workflow. The manual candidate network is independent of the formal eRegulon count.")
else:
    require_nonempty(scplus_obj.uns["eRegulons"], "eRegulons from the original GRN settings")

    scplus_obj

    ensure_grouping_columns(scplus_obj, ["GEX", "ACC"])
    run_scenicplus(
        scplus_obj=scplus_obj,
        variable=["GEX", "ACC"],
        species=None,
        assembly=None,
        tf_file=TF_FILE,
        save_path=OUT_DIR,
        n_cpu=16,
        _temp_dir=None
    )

    with open(f"{OUT_DIR}/final_scplus_obj.pkl", "wb") as f:
        dill.dump(scplus_obj, f)

    print("Done.")

print(type(scplus_obj.menr))
print(scplus_obj.menr.keys())

for k, v in scplus_obj.menr.items():
    print("\nMENR KEY:", k)
    print("type:", type(v))
    if hasattr(v, "cistromes"):
        print("cistromes keys:", v.cistromes.keys())
        for kk, vv in v.cistromes.items():
            try:
                print("  ", kk, type(vv), len(vv))
            except Exception:
                print("  ", kk, type(vv))
    break

with open("/data/work/scenic/scenicplus_hecker_NSC/menr_rebuilt.pkl", "rb") as f:
    menr = dill.load(f)

import re

ctx = menr["CTX_Topic1_All"]
subobj = ctx["1"]

cistrome_tfs_ext = set(subobj.cistromes["Region_set"].keys())
tf2g_tfs = set(scplus_obj.uns["TF2G_adj"]["TF"])

print("direct overlap:", len(cistrome_tfs_ext & tf2g_tfs))

cistrome_tfs_base = {re.sub(r"_extended.*$", "", x) for x in cistrome_tfs_ext}
print("base overlap:", len(cistrome_tfs_base & tf2g_tfs))

print("example extended:", list(cistrome_tfs_ext)[:20])
print("example stripped:", list(cistrome_tfs_base)[:20])

import re
from collections import defaultdict

tf2g_tfs = set(scplus_obj.uns["TF2G_adj"]["TF"])
manual_cistromes = defaultdict(set)

for menr_key, menr_val in menr.items():

    if menr_key.startswith("CTX_"):
        objs = menr_val.values()

    elif menr_key.startswith("DEM_"):
        objs = [menr_val]

    else:
        continue

    for obj in objs:
        if not hasattr(obj, "cistromes"):
            continue

        region_set = obj.cistromes.get("Region_set", {})
        if not isinstance(region_set, dict):
            continue

        for tf_ext, regs in iter_tf_regions(region_set):

            tf = re.sub(r"_extended.*$", "", tf_ext)

            if tf in tf2g_tfs:
                manual_cistromes[tf].update(list(regs))

manual_cistromes = {
    tf: sorted(regs)
    for tf, regs in manual_cistromes.items()
    if len(regs) > 0
}

print("n manual cistromes:", len(manual_cistromes))
print("first 20 TFs:", list(manual_cistromes.keys())[:20])

scplus_obj.uns["Cistromes"] = {
    "Manual_stripped_extended": manual_cistromes
}

print("manual cistrome TFs:", len(scplus_obj.uns["Cistromes"]["Manual_stripped_extended"]))
print("TF2G TFs:", scplus_obj.uns["TF2G_adj"]["TF"].nunique())
print(
    "final overlap:",
    len(set(scplus_obj.uns["Cistromes"]["Manual_stripped_extended"].keys()) &
        set(scplus_obj.uns["TF2G_adj"]["TF"]))
)

print(scplus_obj.uns["region_to_gene"].columns)
print(scplus_obj.uns["region_to_gene"].head())

r2g = scplus_obj.uns["region_to_gene"].copy()

region_col = None
for c in ["Region", "region", "regions"]:
    if c in r2g.columns:
        region_col = c
        break

print("region_col:", region_col)

manual = scplus_obj.uns["Cistromes"]["Manual_stripped_extended"]

bad_tfs = [tf for tf, regs in manual.items() if regs is None or len(regs) == 0]
print("bad TFs:", len(bad_tfs))
print("example bad TFs:", bad_tfs[:20])

sample_tf = list(manual.keys())[0]
print("sample TF:", sample_tf)
print("sample regs type:", type(manual[sample_tf]))
print("sample regs first 10:", list(manual[sample_tf])[:10])

manual_regions = set()
for regs in manual.values():
    if regs is not None:
        manual_regions.update(map(str, regs))

r2g_regions = set(map(str, r2g[region_col]))

print("manual regions:", len(manual_regions))
print("r2g regions:", len(r2g_regions))
print("region overlap:", len(manual_regions & r2g_regions))

print("manual-only example:", list(manual_regions - r2g_regions)[:10])
print("r2g-only example:", list(r2g_regions - manual_regions)[:10])


def add_chr_to_region(region):
    region = str(region)
    chrom, coords = region.split(":")
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    return f"{chrom}:{coords}"

manual = scplus_obj.uns["Cistromes"]["Manual_stripped_extended"]

manual_chr = {
    tf: [add_chr_to_region(r) for r in regs]
    for tf, regs in manual.items()
}

scplus_obj.uns["Cistromes"]["Manual_stripped_extended_chr"] = manual_chr

manual_regions_chr = set()
for regs in manual_chr.values():
    manual_regions_chr.update(map(str, regs))

r2g = scplus_obj.uns["region_to_gene"].copy()
r2g_regions = set(map(str, r2g["region"]))

print("manual_chr regions:", len(manual_regions_chr))
print("r2g regions:", len(r2g_regions))
print("region overlap:", len(manual_regions_chr & r2g_regions))

print("manual-only example:", list(manual_regions_chr - r2g_regions)[:10])
print("r2g-only example:", list(r2g_regions - manual_regions_chr)[:10])

r2g = scplus_obj.uns["region_to_gene"].copy()

gene_col = None
for c in ["Gene", "gene", "target"]:
    if c in r2g.columns:
        gene_col = c
        break

print("region_col:", region_col)
print("gene_col:", gene_col)
print(r2g.head())

from collections import defaultdict

tf2g = scplus_obj.uns["TF2G_adj"].copy()
manual_chr = scplus_obj.uns["Cistromes"]["Manual_stripped_extended_chr"]

valid_cistromes = {}
stats = []

for tf, regs in manual_chr.items():
    regs = set(map(str, regs))
    if len(regs) == 0:
        continue

    tf_targets = set(tf2g.loc[tf2g["TF"] == tf, "target"])
    if len(tf_targets) == 0:
        continue

    r2g_sub = r2g[r2g[region_col].astype(str).isin(regs)].copy()
    if r2g_sub.empty:
        continue

    r2g_genes = set(r2g_sub[gene_col].astype(str))
    overlap_genes = tf_targets & r2g_genes

    if len(overlap_genes) == 0:
        continue

    r2g_sub = r2g_sub[r2g_sub[gene_col].astype(str).isin(overlap_genes)].copy()
    kept_regions = sorted(set(r2g_sub[region_col].astype(str)))

    if len(kept_regions) == 0:
        continue

    valid_cistromes[tf] = kept_regions
    stats.append((tf, len(kept_regions), len(overlap_genes)))

print("n valid TF cistromes:", len(valid_cistromes))
print("first 20 TFs:", list(valid_cistromes.keys())[:20])

stats = sorted(stats, key=lambda x: (x[2], x[1]), reverse=True)
print("top 20 stats (TF, n_regions, n_genes):")
print(stats[:20])

scplus_obj.uns["Cistromes"]["Manual_valid_chr"] = valid_cistromes

print("Manual_valid_chr TFs:", len(scplus_obj.uns["Cistromes"]["Manual_valid_chr"]))

require_nonempty(valid_cistromes, "TF cistromes supported by TF2G and R2G")

r2g = scplus_obj.uns["region_to_gene"].copy()
r2g_pos = r2g[r2g["rho"] > 0].copy()

print("all r2g:", len(r2g))
print("positive r2g:", len(r2g_pos))

scplus_obj.uns["region_to_gene_pos"] = r2g_pos

pos_regions = set(r2g_pos["region"].astype(str))

manual_valid_chr = scplus_obj.uns["Cistromes"]["Manual_valid_chr"]

manual_valid_chr_pos = {
    tf: [r for r in regs if str(r) in pos_regions]
    for tf, regs in manual_valid_chr.items()
}

manual_valid_chr_pos = {
    tf: regs for tf, regs in manual_valid_chr_pos.items()
    if len(regs) > 0
}

scplus_obj.uns["Cistromes"]["Manual_valid_chr_pos"] = manual_valid_chr_pos

print("manual_valid_chr TFs:", len(manual_valid_chr))
print("manual_valid_chr_pos TFs:", len(manual_valid_chr_pos))

manual_pos_regions = set()
for regs in manual_valid_chr_pos.values():
    manual_pos_regions.update(map(str, regs))

print("manual pos regions:", len(manual_pos_regions))
print("positive r2g regions:", len(set(r2g_pos["region"].astype(str))))
print("region overlap:", len(manual_pos_regions & set(r2g_pos["region"].astype(str))))

r2g = scplus_obj.uns["region_to_gene_pos"]
tf2g = scplus_obj.uns["TF2G_adj"]

gene_col = "gene" if "gene" in r2g.columns else "target"

results = []

for tf, regs in manual_valid_chr_pos.items():
    sub = r2g[r2g["region"].isin(regs)]
    if sub.empty:
        continue

    tf_genes = set(tf2g.loc[tf2g["TF"] == tf, "target"])
    r2g_genes = set(sub[gene_col])

    overlap = tf_genes & r2g_genes

    results.append((tf, len(overlap)))

print(sorted(results, key=lambda x: x[1], reverse=True)[:20])
print("TFs with >=1 gene:", sum(1 for _, n in results if n > 0))

import pandas as pd

r2g = scplus_obj.uns["region_to_gene_pos"].copy()
tf2g = scplus_obj.uns["TF2G_adj"].copy()
manual_valid_chr_pos = scplus_obj.uns["Cistromes"]["Manual_valid_chr_pos"]

region_col = "region"
gene_col = "gene" if "gene" in r2g.columns else "target"

simple_egrns = []
summary_rows = []

for tf, regs in manual_valid_chr_pos.items():
    regs = set(map(str, regs))
    if len(regs) == 0:
        continue

    tf2g_sub = tf2g[tf2g["TF"] == tf].copy()
    if tf2g_sub.empty:
        continue
    tf_targets = set(tf2g_sub["target"].astype(str))

    r2g_sub = r2g[r2g[region_col].astype(str).isin(regs)].copy()
    if r2g_sub.empty:
        continue

    r2g_genes = set(r2g_sub[gene_col].astype(str))
    overlap_genes = tf_targets & r2g_genes
    if len(overlap_genes) == 0:
        continue

    r2g_sub = r2g_sub[r2g_sub[gene_col].astype(str).isin(overlap_genes)].copy()
    if r2g_sub.empty:
        continue

    kept_regions = sorted(set(r2g_sub[region_col].astype(str)))
    kept_genes = sorted(set(r2g_sub[gene_col].astype(str)))

    tf2g_sub2 = tf2g_sub[tf2g_sub["target"].astype(str).isin(kept_genes)].copy()

    simple_egrns.append({
        "transcription_factor": tf,
        "genes": kept_genes,
        "regions": kept_regions,
        "n_genes": len(kept_genes),
        "n_regions": len(kept_regions),
        "tf2g_sub": tf2g_sub2,
        "r2g_sub": r2g_sub
    })

    summary_rows.append({
        "transcription_factor": tf,
        "n_genes": len(kept_genes),
        "n_regions": len(kept_regions),
        "mean_tf2g_importance": tf2g_sub2["importance"].mean() if len(tf2g_sub2) > 0 else None,
        "mean_tf2g_rho": tf2g_sub2["rho"].mean() if len(tf2g_sub2) > 0 else None,
        "mean_r2g_importance": r2g_sub["importance"].mean() if "importance" in r2g_sub.columns else None,
        "mean_r2g_rho": r2g_sub["rho"].mean() if "rho" in r2g_sub.columns else None,
    })

require_nonempty(summary_rows, "simple eRegulons supported by the original positive R2G links")

simple_egrns_df = pd.DataFrame(summary_rows).sort_values(
    ["n_genes", "n_regions"], ascending=False
).reset_index(drop=True)

print("n simple eRegulons:", len(simple_egrns))
print(simple_egrns_df.head(20))

OUT_TSV = result_path("/data/work/scenic/NSC_simple_eRegulons_summary.tsv")
simple_egrns_df.to_csv(OUT_TSV, sep="\t", index=False)
print("saved:", OUT_TSV)

scplus_obj.uns["simple_eRegulons"] = simple_egrns
scplus_obj.uns["simple_eRegulons_summary"] = simple_egrns_df

with open(result_path("/data/work/scenic/scplus_NSC_with_simple_eRegulons.pkl"), "wb") as f:
    dill.dump(scplus_obj, f)

print("saved scplus object with simple eRegulons")

import pandas as pd

r2g = scplus_obj.uns["region_to_gene_pos"]
tf2g = scplus_obj.uns["TF2G_adj"]

gene_col = "gene" if "gene" in r2g.columns else "target"

simple_eRegs_df = []

for tf, regs in manual_valid_chr_pos.items():

    sub = r2g[r2g["region"].isin(regs)]
    if sub.empty:
        continue

    tf_genes = set(tf2g.loc[tf2g["TF"] == tf, "target"])
    r2g_genes = set(sub[gene_col])

    genes = tf_genes & r2g_genes
    if len(genes) == 0:
        continue

    sub_valid = sub[sub[gene_col].isin(genes)].copy()

    df = pd.DataFrame({
        "TF": tf,
        "Gene": sub_valid[gene_col].values,
        "region": sub_valid["region"].values
    })

    simple_eRegs_df.append(df)

print("constructed simple_eRegulons:", len(simple_eRegs_df))

scplus_obj.uns["simple_eRegulon_triplets"] = simple_eRegs_df

LOAD_PKL = result_path("/data/work/scenic/scplus_NSC_with_simple_eRegulons.pkl")
TF_FILE = "/data/work/scenic/chicken_tfs.txt"
OUT_DIR = "/data/work/scenic/scenicplus_results"

with open(LOAD_PKL, "rb") as f:
    scplus_obj = dill.load(f)

print(sorted(scplus_obj.uns.keys()))

scplus_obj.uns["simple_eRegulon_triplets"] = simple_eRegs_df

tf2g = scplus_obj.uns["TF2G_adj"].copy()

tf2g = tf2g.rename(columns={
    "target": "Gene",
    "importance": "TF2G_importance",
    "regulation": "TF2G_regulation",
    "rho": "TF2G_rho",
    "importance_x_abs_rho": "TF2G_importance_x_abs_rho",
    "importance_x_rho": "TF2G_importance_x_rho",
})

merged_all = []

for df in scplus_obj.uns["simple_eRegulon_triplets"]:
    tf = df["TF"].iloc[0]

    tf2g_sub = tf2g[tf2g["TF"] == tf]

    merged = df.merge(
        tf2g_sub,
        on=["TF", "Gene"],
        how="inner"
    )

    merged_all.append(merged)

egrn_metadata = pd.concat(merged_all, ignore_index=True)

scplus_obj.uns["eRegulon_metadata_wrapper"] = scplus_obj.uns.get("eRegulon_metadata")
scplus_obj.uns["eRegulon_metadata"] = egrn_metadata

print(egrn_metadata.shape)
egrn_metadata.head()

eRegs = regulon_records(scplus_obj.uns["simple_eRegulons"])
require_nonempty(eRegs, "simple eRegulons for scoring")

print(type(eRegs[0]))

print(dir(eRegs[0]))

try:

    print(list(eRegs[0].keys()))
except:

    print([attr for attr in dir(eRegs[0]) if not attr.startswith("__")])

if "transcription_factor" in eRegs[0]:
    print("TF field = transcription_factor")
elif "tf" in eRegs[0]:
    print("TF field = tf")
else:
    print("Unable to identify the TF field")

import numpy as np
import pandas as pd
from scipy.stats import rankdata, zscore

X = scplus_obj.X_EXP
genes = np.array(scplus_obj.gene_names)

gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}

for e in eRegs:
    tf_name = e["transcription_factor"]

    gene_list = e.get("genes", [])

    if len(gene_list) < 5:
        continue

    idx = [gene_index[g] for g in gene_list if g in gene_index]

    if len(idx) < 5:
        continue

    expr = X[:, idx]

    ranked = np.apply_along_axis(
        lambda x: rankdata(x, method="average"),
        1,
        expr
    )

    score = ranked.mean(axis=1) / ranked.shape[1]

    score = score / np.log1p(len(idx))

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

score_df = score_df.apply(zscore, axis=0)

scplus_obj.uns["eRegulon_scores"] = score_df

print("TF activity matrix shape:", score_df.shape)

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["rank_score_zscore"] = score_df.copy()

type(scplus_obj.uns["simple_eRegulons"])

type(scplus_obj.uns["simple_eRegulons"])

len(scplus_obj.uns["simple_eRegulons"])

scplus_obj.uns["simple_eRegulons"][:3]

import numpy as np

X = scplus_obj.X_EXP
if not isinstance(X, np.ndarray):
    X = X.toarray()

X = np.asarray(X, dtype=np.float64)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

MIN_GENES = 10
MAX_GENES = 1000
MIN_VARIANCE = 1e-4

filtered_eRegs = []
tf_quality = {}

for e in eRegs:

    tf = e["transcription_factor"]
    gene_list = e.get("genes", [])

    idx = [gene_index[g] for g in gene_list if g in gene_index]

    if len(idx) < MIN_GENES or len(idx) > MAX_GENES:
        continue

    expr = X[:, idx]

    support = (expr > 0).mean()

    activity = expr.mean(axis=1)
    var = np.var(activity)

    if var < MIN_VARIANCE:
        continue

    filtered_eRegs.append(e)

    tf_quality[tf] = {
        "n_genes": len(idx),
        "variance": var
    }

print("Original eRegs:", len(eRegs))
print("Filtered eRegs:", len(filtered_eRegs))

import pandas as pd

tf_quality_df = pd.DataFrame(tf_quality).T
tf_quality_df = tf_quality_df.sort_values("variance", ascending=False)

print("\nTop TFs by variance signal:")
print(tf_quality_df.head(10))

import numpy as np
import pandas as pd
from scipy.stats import rankdata

X = scplus_obj.X_EXP

if not isinstance(X, np.ndarray):
    X = X.toarray()

X = np.asarray(X, dtype=np.float64)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}


def AUCell_score(expr_matrix, regulon_idx, top_pct=0.1):
    n_cells, n_genes = expr_matrix.shape
    auc_scores = np.zeros(n_cells, dtype=np.float64)

    ranked = np.array([rankdata(-row, method="max") for row in expr_matrix])

    top_n = max(1, int(n_genes * top_pct))

    for i in range(n_cells):
        cell_ranks = ranked[i, regulon_idx]
        hits_in_top = np.sum(cell_ranks <= top_n)
        auc_scores[i] = hits_in_top / len(regulon_idx)

    return auc_scores

for e in filtered_eRegs:
    tf_name = e["transcription_factor"]
    gene_list = e.get("genes", [])

    idx = [gene_index[g] for g in gene_list if g in gene_index]
    if len(idx) < 5:
        continue

    expr = X[:, idx]

    score = AUCell_score(expr, np.arange(expr.shape[1]), top_pct=0.1)

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

scplus_obj.uns["eRegulon_AUCell_scores"] = score_df

print("Filtered AUCell matrix shape:", score_df.shape)
print("Min:", score_df.min().min(),
      "Max:", score_df.max().max(),
      "Mean:", score_df.mean().mean())

print("\nTop TFs by mean activity:")
print(score_df.mean().sort_values(ascending=False).head(10))

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["filtered_AUCell_top_0_1"] = score_df.copy()

score_df.head()

score_df.head()

score_df.head()

celltype = pd.Series(
    scplus_obj.metadata_cell["GEX_celltype_final"].values,
    index=scplus_obj.cell_names,
    name="celltype_final"
)

score_df_with_meta = score_df.join(celltype)

score_df_with_meta.head()

OUT_TSV = result_path("/data/work/scenic/chicken_NSC_AUC_score_df_with_meta.tsv")
score_df_with_meta.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

import matplotlib.pyplot as plt

tf = "EOMES"

plot_df = score_df_with_meta[[tf, "celltype_final"]].dropna()

plt.figure(figsize=(8, 4))
plot_df.boxplot(column=tf, by="celltype_final", rot=90)
plt.title(tf)
plt.suptitle("")
plt.ylabel("Gene-based eRegulon mean expression score")
plt.tight_layout()
plt.show()

import matplotlib.pyplot as plt

tf = "RBPJ"

plot_df = score_df_with_meta[[tf, "celltype_final"]].dropna()

plt.figure(figsize=(8, 4))
plot_df.boxplot(column=tf, by="celltype_final", rot=90)
plt.title(tf)
plt.suptitle("")
plt.ylabel("Gene-based eRegulon mean expression score")
plt.tight_layout()
plt.show()

import matplotlib.pyplot as plt

tf = "MEIS2"

plot_df = score_df_with_meta[[tf, "celltype_final"]].dropna()

plt.figure(figsize=(8, 4))
plot_df.boxplot(column=tf, by="celltype_final", rot=90)
plt.title(tf)
plt.suptitle("")
plt.ylabel("Gene-based eRegulon mean expression score")
plt.tight_layout()
plt.show()

from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ref = plot_df.loc[
    plot_df["celltype_final"] == "NSC",
    tf
]

targets = ["EXC_GLU-8", "aNSC", "neuroblast"]

pvals = []

for ct in targets:
    group = plot_df.loc[
        plot_df["celltype_final"] == ct,
        tf
    ]

    stat, p = mannwhitneyu(
        ref,
        group,
        alternative="two-sided"
    )

    pvals.append(p)

adj_p = multipletests(
    pvals,
    method="fdr_bh"
)[1]

for ct, p, padj in zip(targets, pvals, adj_p):
    print(
        f"NSC vs {ct}: "
        f"raw p={p:.3e}, "
        f"FDR={padj:.3e}"
    )

from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ref = plot_df.loc[
    plot_df["celltype_final"] == "EXC_GLU-8",
    tf
]

targets = ["NSC", "aNSC", "neuroblast"]

pvals = []

for ct in targets:
    group = plot_df.loc[
        plot_df["celltype_final"] == ct,
        tf
    ]

    stat, p = mannwhitneyu(
        ref,
        group,
        alternative="two-sided"
    )

    pvals.append(p)

adj_p = multipletests(
    pvals,
    method="fdr_bh"
)[1]

for ct, p, padj in zip(targets, pvals, adj_p):
    print(
        f"EXC_GLU-8 vs {ct}: "
        f"raw p={p:.3e}, "
        f"FDR={padj:.3e}"
    )

ct_mean = score_df_with_meta.groupby("celltype_final").mean()

ct_z = ct_mean.apply(lambda x: (x - x.mean()) / x.std(), axis=0)

OUT_TSV = result_path("/data/work/scenic/mean_by_celltype_chicken_NSC_AUC_zscore_flitered3.tsv")
ct_z.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

print(eRegs[0]["transcription_factor"])
print(len(eRegs[0]["genes"]))
print([g for g in eRegs[0]["genes"] if g in gene_index])

print(type(scplus_obj.X_EXP))

print(list(gene_index.keys())[:10])

for e in eRegs:
    idx = [gene_index[g.upper()] for g in e["genes"] if g.upper() in gene_index]
    print(e["transcription_factor"], len(idx), "/", len(e["genes"]))

import numpy as np
import pandas as pd
from scipy.stats import rankdata, zscore

X = scplus_obj.X_EXP

if not isinstance(X, np.ndarray):
    X = X.toarray()

X = X.astype(np.float32)

X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}

for e in eRegs:

    tf_name = e["transcription_factor"]
    gene_list = e.get("genes", [])

    idx = [gene_index[g] for g in gene_list if g in gene_index]

    if len(idx) < 5:
        continue

    expr = X[:, idx]

    try:
        ranked = np.apply_along_axis(
            lambda x: rankdata(x, method="average"),
            1,
            expr
        )

        score = ranked.mean(axis=1) / ranked.shape[1]

    except Exception:

        score = expr.mean(axis=1)

    score = score / np.log1p(len(idx))

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

score_df = score_df.fillna(0)
score_df = score_df.replace([np.inf, -np.inf], 0)

score_df = score_df.apply(zscore, axis=0)

scplus_obj.uns["eRegulon_scores"] = score_df

print("TF activity matrix shape:", score_df.shape)

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["safe_rank_score_zscore"] = score_df.copy()

e = eRegs[0]

idx = [gene_index[g] for g in e["genes"] if g in gene_index]

X = scplus_obj.X_EXP
if not isinstance(X, np.ndarray):
    X = X.toarray()

expr = X[:, idx]

print("=== BASIC ===")
print(expr.shape)
print(np.isnan(expr).sum())
print(np.mean(expr))

print("=== VARIANCE ===")
print(np.std(expr, axis=0)[:10])

print("=== CELL VARIANCE ===")
print(np.std(expr, axis=1)[:10])

import numpy as np
import pandas as pd
from scipy.stats import rankdata

X = scplus_obj.X_EXP

if not isinstance(X, np.ndarray):
    X = X.toarray()

X = np.asarray(X, dtype=np.float64)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}

for e in eRegs:

    tf_name = e["transcription_factor"]
    gene_list = e.get("genes", [])

    print(f"Processing TF: {tf_name}, regulon size: {len(gene_list)}")

    idx = [gene_index[g] for g in gene_list if g in gene_index]

    print(f"  Matched genes in expression matrix: {len(idx)}")

    if len(idx) < 5:
        print("  Skipped due to small regulon after matching.")
        continue

    expr = X[:, idx]

    print(f"  expr shape: {expr.shape}, mean: {expr.mean():.4f}, std: {expr.std():.4f}")

    try:
        ranked = np.vstack([
            rankdata(cell, method="average")
            for cell in expr
        ])
        score = ranked.mean(axis=1) / ranked.shape[1]

        print(f"  Ranked mean: {score.mean():.4f}, min: {score.min():.4f}, max: {score.max():.4f}")
    except Exception as exc:
        print(f"  Rankdata failed for TF {tf_name}: {exc}")
        score = expr.mean(axis=1)

    score = score / np.log1p(max(len(idx), 1))

    score = np.nan_to_num(score, nan=0.0)

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

score_df = score_df.fillna(0)
score_df = score_df.replace([np.inf, -np.inf], 0)

scplus_obj.uns["eRegulon_scores"] = score_df

print("\n=== TF activity matrix summary ===")
print("Shape:", score_df.shape)
print("NaN count:", score_df.isna().sum().sum())
print("Min:", score_df.min().min(), "Max:", score_df.max().max(), "Mean:", score_df.mean().mean())
print("Top TFs by mean score:", score_df.mean().sort_values(ascending=False).head())

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["robust_rank_score"] = score_df.copy()

import numpy as np
import pandas as pd
from scipy.stats import rankdata

X = scplus_obj.X_EXP

if not isinstance(X, np.ndarray):
    X = X.toarray()

X = np.asarray(X, dtype=np.float64)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}


def AUCell_score(expr_matrix, regulon_idx, top_pct=0.05):
    n_cells, n_genes = expr_matrix.shape
    auc_scores = np.zeros(n_cells, dtype=np.float64)

    ranked = np.array([rankdata(-row, method="max") for row in expr_matrix])

    top_n = max(1, int(n_genes * top_pct))

    for i in range(n_cells):
        cell_ranks = ranked[i, regulon_idx]
        hits_in_top = np.sum(cell_ranks <= top_n)
        auc_scores[i] = hits_in_top / len(regulon_idx)

    return auc_scores

for e in eRegs:
    tf_name = e["transcription_factor"]
    gene_list = e.get("genes", [])

    idx = [gene_index[g] for g in gene_list if g in gene_index]
    if len(idx) < 5:
        continue

    expr = X[:, idx]

    score = AUCell_score(expr, np.arange(expr.shape[1]), top_pct=0.05)

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

scplus_obj.uns["eRegulon_AUCell_scores"] = score_df

print("TF activity (AUCell-like) matrix shape:", score_df.shape)
print("Min:", score_df.min().min(), "Max:", score_df.max().max(), "Mean:", score_df.mean().mean())

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["AUCell_top_0_05"] = score_df.copy()

import numpy as np
import pandas as pd
from scipy.stats import rankdata

X = scplus_obj.X_EXP

if not isinstance(X, np.ndarray):
    X = X.toarray()

X = np.asarray(X, dtype=np.float64)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

genes = np.array(scplus_obj.gene_names)
gene_index = {g: i for i, g in enumerate(genes)}

tf_matrix = {}


def AUCell_score(expr_matrix, regulon_idx, top_pct=0.1):
    n_cells, n_genes = expr_matrix.shape
    auc_scores = np.zeros(n_cells, dtype=np.float64)

    ranked = np.array([rankdata(-row, method="max") for row in expr_matrix])

    top_n = max(1, int(n_genes * top_pct))

    for i in range(n_cells):
        cell_ranks = ranked[i, regulon_idx]
        hits_in_top = np.sum(cell_ranks <= top_n)
        auc_scores[i] = hits_in_top / len(regulon_idx)

    return auc_scores

for e in eRegs:
    tf_name = e["transcription_factor"]
    gene_list = e.get("genes", [])

    idx = [gene_index[g] for g in gene_list if g in gene_index]
    if len(idx) < 5:
        continue

    expr = X[:, idx]

    score = AUCell_score(expr, np.arange(expr.shape[1]), top_pct=0.1)

    tf_matrix[tf_name] = score

score_df = pd.DataFrame(tf_matrix)
score_df.index = scplus_obj.cell_names

scplus_obj.uns["eRegulon_AUCell_scores"] = score_df

print("TF activity (AUCell-like) matrix shape:", score_df.shape)
print("Min:", score_df.min().min(), "Max:", score_df.max().max(), "Mean:", score_df.mean().mean())

scplus_obj.uns.setdefault("notebook_scoring_alternatives", {})["AUCell_top_0_1"] = score_df.copy()

score_df.head()

score_df.head()

celltype = pd.Series(
    scplus_obj.metadata_cell["GEX_celltype_final"].values,
    index=scplus_obj.cell_names,
    name="celltype_final"
)

score_df_with_meta = score_df.join(celltype)

score_df_with_meta.head()

ct_mean = score_df_with_meta.groupby("celltype_final").mean()

ct_z = ct_mean.apply(lambda x: (x - x.mean()) / x.std(), axis=0)

ct_mean.head()

ct_z.head()

OUT_TSV = result_path("/data/work/scenic/mean_by_celltype_chicken_NSC_AUC_zscore.tsv")
ct_z.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

mean_by_celltype = score_df_with_meta.groupby("celltype_final").mean()

mean_by_celltype.head()

OUT_TSV = result_path("/data/work/scenic/mean_by_celltype_chicken_NSC_AUC.tsv")
mean_by_celltype.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

import pandas as pd
import numpy as np

scores_df = pd.DataFrame(scplus_obj.uns["eRegulon_scores"])

scores_df.index = scplus_obj.cell_names

scores_df.head()

celltype = pd.Series(
    scplus_obj.metadata_cell["GEX_celltype_final"].values,
    index=scplus_obj.cell_names,
    name="celltype_final"
)

score_df_with_meta = scores_df.join(celltype)

score_df_with_meta.head()

mean_by_celltype = score_df_with_meta.groupby("celltype_final").mean()

mean_by_celltype.head()

OUT_TSV = result_path("/data/work/scenic/mean_by_celltype_chicken_OL.tsv")
mean_by_celltype.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

import numpy as np
import pandas as pd
from scipy import sparse

eRegs = scplus_obj.uns["simple_eRegulons"]

X = scplus_obj.X_ACC

regions = np.array(scplus_obj.region_names)
region_index = {r: i for i, r in enumerate(regions)}

region_scores = {}
region_score_info = []

for i, e in enumerate(eRegs):
    tf = e["transcription_factor"]
    region_list = e["regions"]

    idx = [region_index[r] for r in region_list if r in region_index]

    if len(idx) == 0:
        continue

    subX = X[idx, :]

    if sparse.issparse(subX):
        score = np.asarray(subX.mean(axis=0)).ravel()
    else:
        score = np.asarray(subX).mean(axis=0)

    region_scores[tf] = score

    region_score_info.append({
        "TF": tf,
        "simple_eRegulon_index": i,
        "n_regions_total": len(region_list),
        "n_regions_matched": len(idx),
        "n_genes": len(e.get("genes", []))
    })

scplus_obj.uns["eRegulon_region_mean_scores"] = region_scores
scplus_obj.uns["eRegulon_region_mean_score_info"] = pd.DataFrame(region_score_info)

print("n region scores:", len(region_scores))
print("score length example:", len(next(iter(region_scores.values()))))
print("n cells:", len(scplus_obj.cell_names))

scplus_obj.uns["eRegulon_region_mean_score_info"].head()

region_score_df = pd.DataFrame(
    scplus_obj.uns["eRegulon_region_mean_scores"],
    index=scplus_obj.cell_names
)

print(region_score_df.shape)
region_score_df.head()

meta = scplus_obj.metadata_cell.copy()
meta.index = scplus_obj.cell_names

region_score_df_with_meta = region_score_df.join(meta[["GEX_celltype_final"]])

mean_region_by_celltype = (
    region_score_df_with_meta
    .groupby("GEX_celltype_final")
    .mean()
)

mean_region_by_celltype.head()

OUT_TSV = result_path("/data/work/scenic/mean_region_by_celltype_chicken_NSC.tsv")
mean_region_by_celltype.to_csv(OUT_TSV, sep="\t", index=True)
print("saved:", OUT_TSV)

with open(result_path(f"{OUT_DIR}/scplus_NSC_with_all_scoring_alternatives.pkl"), "wb") as f:
    dill.dump(scplus_obj, f)
