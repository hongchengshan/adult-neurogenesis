#!/usr/bin/env python3

from pathlib import Path
import scanpy as sc

path = "/data/work/pica_serica/data/input/W202511170015174/Copy-scRNA-seq_v3/LDVR2025.6.17/output/filter_feature.h5ad"

if not Path(path).is_file():
    legacy = path.replace("pica_serica", "_".join(["pica"] * 2))
    if Path(legacy).is_file():
        print("Reading the historical H5AD under its former name.")
        path = legacy
adata = sc.read_h5ad(path)
print(adata)

import numpy as np
import pandas as pd

genes_all = [
    "MRP63","MRPL1","MRPL13","MRPL14","MRPL15","MRPL18","MRPL19","MRPL20",
    "MRPL22","MRPL23","MRPL27","MRPL28","MRPL30","MRPL32","MRPL38","MRPL39",
    "MRPL40","MRPL41","MRPL42","MRPL43","MRPL45","MRPL46","MRPL47","MRPL50",
    "MRPS10","MRPS11","MRPS14","MRPS17","MRPS18A","MRPS18C","MRPS2","MRPS22",
    "MRPS23","MRPS27","MRPS30","MRPS31","MRPS33","MRPS34","MRPS35","MRPS36",
    "MRPS5","MRPS6","MRPS7","MRPS9",
    "RPL11","RPL12","RPL13","RPL15","RPL17","RPL21","RPL22","RPL22L1",
    "RPL23","RPL23A","RPL24","RPL27","RPL3","RPL30","RPL31","RPL34","RPL35",
    "RPL35A","RPL36A","RPL37","RPL37A","RPL39","RPL3L","RPL4","RPL5","RPL6",
    "RPL7","RPL7A","RPL8","RPL9","RPLP0","RPLP2",
    "RPS10","RPS12","RPS13","RPS14","RPS15A","RPS2","RPS20","RPS23","RPS25",
    "RPS27A","RPS29","RPS3A","RPS6","RPS7","RPS8",
    "RSL1D1","RSL24D1"
]

genes_all = list(set(genes_all))

present_genes = [g for g in genes_all if g in adata.var_names]
missing_genes = sorted(set(genes_all) - set(present_genes))

print(f"Found {len(present_genes)} genes in the sample:")
print(present_genes)

print("\nGenes not found in the sample:")
print(missing_genes)

import numpy as np
import pandas as pd

genes_all = [
 "MT_ND1",
    "ND2",
    "ND3",
    "ND4",
    "ND4L",
    "ND5",
    "ND6",
    "COX1",
    "COX2",
    "COX3",
    "CYTB",
    "ATP6",
    "ATP8"
]

genes_all = list(set(genes_all))

present_genes = [g for g in genes_all if g in adata.var_names]
missing_genes = sorted(set(genes_all) - set(present_genes))

print(f"Found {len(present_genes)} genes in the sample:")
print(present_genes)

print("\nGenes not found in the sample:")
print(missing_genes)

print(adata.var.columns)
print(adata.var.head())

mt_like_varnames = adata.var_names[
    adata.var_names.str.contains("ND|COX|CYT|ATP", case=False, regex=True)
]
print("Number of putative mitochondrial genes in var_names:", len(mt_like_varnames))
print(mt_like_varnames[:50])

if "gene_symbols" in adata.var.columns:
    mt_like_symbols = adata.var["gene_symbols"][
        adata.var["gene_symbols"].str.contains("MT", case=False, regex=True)
    ]
    print("Number of putative mitochondrial genes in gene_symbols:", len(mt_like_symbols))
    print(mt_like_symbols[:50])
