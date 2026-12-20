#!/usr/bin/env python3

from samap.mapping import SAMAP

from samap.analysis import (get_mapping_scores, GenePairFinder,
                            sankey_plot, chord_plot, CellTypeTriangles,
                            ParalogSubstitutions, FunctionalEnrichment,
                            convert_eggnog_to_homologs, GeneTriangles)

from samalg import SAM

import pandas as pd

A=pd.read_csv('/data/work/samap/Tel/protein/maps/GGHS/GG_to_HS.txt',sep='\t',index_col=0,header=None)
B=pd.read_csv('/data/work/samap/Tel/protein/maps/GGHS/HS_to_GG.txt',sep='\t',index_col=0,header=None)

A.head()

fn1 = '/data/work/samap/Tel/hecker_NSC_OL_lineage_final.h5ad'
fn2 = '/data/work/samap/Tel/human_NSC_OL_lineage_final.h5ad'

filenames = {'GG':fn1,'HS':fn2}

sam1=SAM()
sam1.load_data(fn1)

sam2=SAM()
sam2.load_data(fn2)

sam1.adata.var_names=["GG_"+idx for idx in sam1.adata.var_names]
sam2.adata.var_names=["HS_"+idx for idx in sam2.adata.var_names]

sam1.adata.var_names

sam2.adata.var_names

import numpy as np

sam1.adata.var["weights"] = np.ones(sam1.adata.shape[1])
sam2.adata.var["weights"] = np.ones(sam2.adata.shape[1])

import scanpy as sc
import numpy as np

sam1 = SAM()
sam1.load_data(fn1)
sc.pp.neighbors(sam1.adata)

sam1.adata.uns["run_args"] = {"preprocessing": "StandardScaler", "weight_PCs": False}

sam1.adata.var["weights"] = np.ones(sam1.adata.shape[1])

sam2 = SAM()
sam2.load_data(fn2)
sc.pp.neighbors(sam2.adata)
sam2.adata.uns["run_args"] = {"preprocessing": "StandardScaler", "weight_PCs": False}
sam2.adata.var["weights"] = np.ones(sam2.adata.shape[1])

sams = {'GG': sam1, 'HS': sam2}

sm = SAMAP(
    sams,
    f_maps='/data/work/samap/Tel/protein/maps/',
)

sm.run(pairwise=True)
samap = sm.samap

keys = {'GG':'celltype_final','HS':'celltype_final'}

D,MappingTable = get_mapping_scores(sm,keys,n_top = 0)

MappingTable.to_csv('/data/work/samap/MappingTable_GG_HS_NSCs_OL.csv', index=True, header=True)

sm.scatter()
