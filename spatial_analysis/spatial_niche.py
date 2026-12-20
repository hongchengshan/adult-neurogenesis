#!/usr/bin/env python3

import matplotlib
matplotlib.use("Agg")
from pathlib import Path
from spatial_runtime import join_spatial_weights, require_spatial_keys, require_score_genes

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--part", choices=("all", "rctd", "scores"), default="all")
part = parser.parse_args().part

if part in ("all", "rctd"):
    import scanpy as sc
    import pandas as pd
    import numpy as np

    adata = sc.read_h5ad("/data/work/spatial_niche/hecker_bin100.h5ad")

    print(adata)
    print("obs columns:", adata.obs.columns.tolist()[:20])
    print("var names example:", adata.var_names[:10].tolist())

    rctd_results = pd.read_csv('/data/work/spatial_niche/RCTD/chicken_norm_weights.csv', index_col=0)
    rctd_results.index = rctd_results.index.astype(str)
    rctd_results.index = rctd_results.index.str[1:]
    adata = join_spatial_weights(adata, rctd_results)

    rctd_results = pd.read_csv('/data/work/spatial_niche/RCTD/chicken_norm_weights_subclass.csv', index_col=0)
    rctd_results.index = rctd_results.index.astype(str)
    rctd_results.index = rctd_results.index.str[1:]
    adata = join_spatial_weights(adata, rctd_results)

    require_spatial_keys(adata, [
        "Ex_PCs", "HyperP", "NidoP_late", "NidoP_early", "Unknown",
        "Ex_diff_ipc", "MesoP_HyperP_diff", "medialP_HyperP", "MesoP_early",
    ])

    sc.pl.spatial(
        adata,
        color='Ex_PCs',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='Ex_PCs',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='HyperP',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='NidoP_late',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='NidoP_late',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='NidoP_early',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='Unknown',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='Ex_diff_ipc',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='MesoP_HyperP_diff',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='medialP_HyperP',
         cmap='magma',
        spot_size=150,
        show=True
    )

    sc.pl.spatial(
        adata,
        color='MesoP_early',
         cmap='magma',
        spot_size=150,
        show=True
    )

if part in ("all", "scores"):
    import scanpy as sc
    Path(sc.settings.figdir).mkdir(parents=True, exist_ok=True)
    import pandas as pd
    import numpy as np

    adata = sc.read_h5ad("/data/work/spatial_niche/hecker_bin100_raw.h5ad")

    print(adata)
    print("obs columns:", adata.obs.columns.tolist()[:20])
    print("var names example:", adata.var_names[:10].tolist())

    adata

    require_spatial_keys(adata, ["DCX", "DACH2", "SATB2", "LHX2", "NRP2", "SLIT1"])
    if "spatial_leiden" not in adata.obs:
        raise ValueError("Spatial input is missing the original spatial_leiden annotation.")

    sc.pl.spatial(
        adata,
        color="DCX",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    sc.pl.spatial(
        adata,
        color="DCX",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    sc.pl.spatial(
        adata,
        color="DACH2",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    sc.pl.spatial(
        adata,
        color="SATB2",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    sc.pl.spatial(
        adata,
        color="LHX2",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    sc.pl.spatial(
        adata,
        color="NRP2",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    simplified_cluster_annotations = {
        1: "MesoP",
        2: "EntoP",
        3: "NidoP",
        4: "NidoP",
        5: "MesoP",
        6: "HyperP",
        7: "Str",
        8: "NidoP",
        9: "Str",
        10: "Str",
        11: "HyperP",
        12: "MesoP",
        13: "Str",
        14: "Str",
        15: "MedialP/Hp",
        16: "Vasc",
        17: "HyperP",
        18: "Vasc",
        19: "Str",
        20: "HyperP",
        21: "NidoP",
        22: "EntoP",
        23: "NidoP",
        24: "Vasc",
        25: "Vasc",
        26: "NidoP",
        27: "HyperP",
        28: "Str"
    }

    adata.obs['simplified_annotated_spatial_leiden'] = adata.obs['spatial_leiden'].astype(int).map(simplified_cluster_annotations)

    cell_type_colors = {
       'Str': '#FEE9B4', 'NidoP': '#ED5A65',
        'MesoP': '#EF859B', 'CHGB+ CALB2+ nTh': '#9F5F9F',
        'Th': '#C2C1E0', 'WM': '#B9E8EA', 'NIVL': '#FF7F00',
        'SGF': '#98df8a', 'ZIC1+ ZIC2+ nTh': '#F3BAA5',
        'SGC': '#68945c', 'Vasc': '#C6808C', 'SOp': '#9bb496',
        'HSPB7+ nTh': '#EAADEA', 'ArcoP': '#FFC0CB',
        'HyperP': '#FFCCCC', 'EntoP': '#cde6c7',
    "CGL": "#F5F7D0",
    "CML": "#ffd92f",
    "NF": "#f781bf",
    "BS": "#8da0cb",
    "CPL": "#ffec61",
    "MedialP/Hp": "#C0D9D9",
    "TeO": "#9370DB", 'NC': '#F08080', 'Field L': '#D9D9F3', 'SGP': '#67ADB7', 'Imc/Ipc': '#D3E2B7',
        'Field L': '#D9D9F3',"NCC": "#ff461f",
        "NCM": "#f47983",
        "NCL": "#F35336"
    }

    spot_size = 150
    sc.pl.spatial(adata, color='simplified_annotated_spatial_leiden', spot_size=spot_size, palette=cell_type_colors)

    spot_size = 150
    sc.pl.spatial(adata, color='simplified_annotated_spatial_leiden',
        save="_chicken_brain_spatial_niche.pdf", spot_size=spot_size, palette=cell_type_colors)

    sc.pl.spatial(
        adata,
        color="spatial_leiden",

        spot_size=150,
        na_color="black"
    )

    NSC_module = [
        "SLC22A16", "WNT7A", "SLC15A2", "SLC39A12", "VIT", "PLCD1",
        "TGFBR2", "FAM107A", "NR2E1", "LRIG1", "RREB1", "EGF",
        "GJA1", "PREX2", "PLPP3", "SOX9", "TNS1", "VAV3",
        "FGFR3", "SLC25A22", "RFTN2", "ITGA2", "MLC1", "ETNPPL",
        "SLC25A42", "FKBP5", "ITGB5", "GPLD1", "ACOT12", "CSPG5",
        "FGFR2", "FAM167A", "SOX21", "PDZRN3", "SMOX", "NT5E",
        "DOCK1", "PSAT1", "SNX8", "AP1S2", "ANKRD9", "EMX2",
        "MOGAT1", "NEK6", "ADGRG1", "KLF15", "APPL2", "FLOT2",
        "HADH", "ZBTB46", "NR1H3"
    ]

    IMN_module = [
      "GRIN2B", "MAP2", "LINGO1", "ZNF804A", "AFF2", "SOX4",
        "BASP1", "AFAP1", "ST8SIA2", "PLXNA2", "EFNB1", "MN1",
        "KCNQ2", "ST8SIA4", "RSPO3", "TBR1", "SSBP3", "KCNC1",
        "PTPN5", "SYT7", "ZEB2", "MAPRE2", "PDE4D", "KCNT1",
        "TMEFF2", "TBC1D9", "EPHB1", "KIF5C", "SLF1", "SMARCE1",
        "DUSP8", "CTIF", "CELF6", "TTC28", "RNF165", "HNRNPAB",
        "GNG2","BCL11B","SYN3","CCSER1","CELF4","ANKRD10","FIGN","DCX","EDIL3","CLASP1","DCLK2","TUBB3"
    ]

    var_genes = set(adata.var_names)

    NSC_genes_use = [g for g in NSC_module if g in var_genes]
    NSC_genes_missing = [g for g in NSC_module if g not in var_genes]

    IMN_genes_use = [g for g in IMN_module if g in var_genes]
    IMN_genes_missing = [g for g in IMN_module if g not in var_genes]

    print("NSC genes used:", len(NSC_genes_use))
    print(NSC_genes_use)

    print("NSC genes missing:", len(NSC_genes_missing))
    print(NSC_genes_missing)

    print("IMN genes used:", len(IMN_genes_use))
    print(IMN_genes_use)

    print("IMN genes missing:", len(IMN_genes_missing))
    print(IMN_genes_missing)

    require_score_genes(NSC_genes_use, "NSC")
    require_score_genes(IMN_genes_use, "IMN")

    sc.tl.score_genes(
        adata,
        gene_list=NSC_genes_use,
        score_name="NSC_Module_score",
        ctrl_size=50,
        random_state=0,
        use_raw=False
    )

    sc.tl.score_genes(
        adata,
        gene_list=IMN_genes_use,
        score_name="IMN_Module_score",
        ctrl_size=50,
        random_state=0,
        use_raw=False
    )

    adata.obs[["NSC_Module_score", "IMN_Module_score"]].head()

    adata.obs["NSC_Module_score_pos"] = adata.obs["NSC_Module_score"].copy()
    adata.obs.loc[adata.obs["NSC_Module_score_pos"] <= 0, "NSC_Module_score_pos"] = np.nan

    adata.obs["IMN_Module_score_pos"] = adata.obs["IMN_Module_score"].copy()
    adata.obs.loc[adata.obs["IMN_Module_score_pos"] <= 0, "IMN_Module_score_pos"] = np.nan

    sc.pl.spatial(
        adata,
        color=["NSC_Module_score_pos", "IMN_Module_score_pos"],
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    adata_IMN_pos = adata[adata.obs["IMN_Module_score"] > 0].copy()

    sc.pl.spatial(
        adata_IMN_pos,
        color="IMN_Module_score",
        cmap="magma",
        spot_size=150
    )

    adata_IMN_pos = adata[adata.obs["IMN_Module_score"] > 0].copy()

    sc.pl.spatial(
        adata_IMN_pos,
        color="IMN_Module_score",
        cmap="magma",
        spot_size=150
    )

    sc.pl.spatial(
        adata,
        color=["NSC_Module_score", "IMN_Module_score"],
        cmap="magma",
        spot_size=150
    )

    sc.pl.spatial(
        adata,
        color=["NSC_Module_score", "IMN_Module_score"],
        cmap="magma",
        spot_size=150
    )

    import scanpy as sc

    NB_module = [
        "CDH19", "DLC1", "PLP1", "DAAM2", "PTPN3", "ST18", "PPP1R16B",
        "UGT8", "BCAS1", "RNF220", "ERBB4", "IL1RAPL2", "MTUS1", "CREB5",
        "PHYHIPL", "GAB1", "ELMO1", "ZNF536", "LRRTM3", "GRM7", "PKP4",
        "THSD7A", "DOCK1", "MAP7", "ENPP2", "OTUD7A", "LRRC4C",
        "ARHGEF3", "RRBP1", "CDH20", "PTPRE", "FGFR2", "SEMA5B", "CA8",
        "LIMCH1", "SMURF1", "PALM2AKAP2", "SGK1", "KANK1", "RILPL1",
        "FAM102A", "RCAN2", "ZDHHC20", "TTLL7", "LGR5", "PLXDC2",
        "XKR6", "LPAR1", "ZNF385B", "TCF7L2", "THSD7B", "MID1",
        "SLC12A2", "TIMP4", "MTMR2", "SVIL", "PDE7B", "NFASC", "CYTH3",
        "RAPGEF6", "MEGF10", "PRPSAP1", "HIPK2", "SPECC1", "SLK",
        "PTPDC1", "ZDHHC8"
    ]

    NB_module = [
    "TCF7L2","MEGF10","DOCK1" , "FGFR2", "MID1","SEMA5B",
        "CDH19", "DLC1",  "DAAM2", "PTPN3",  "PPP1R16B",
        "RNF220", "ERBB4", "IL1RAPL2", "MTUS1", "CREB5",
        "PHYHIPL", "GAB1", "ELMO1", "ZNF536", "LRRTM3", "GRM7", "PKP4",
        "THSD7A", "MAP7", "ENPP2", "OTUD7A", "LRRC4C",
        "ARHGEF3", "RRBP1", "CDH20", "PTPRE", "CA8",
        "LIMCH1", "SMURF1", "PALM2AKAP2", "SGK1", "KANK1", "RILPL1",
        "FAM102A", "RCAN2", "ZDHHC20", "TTLL7", "LGR5", "PLXDC2",
        "XKR6", "LPAR1", "ZNF385B", "THSD7B",
        "SLC12A2", "TIMP4", "MTMR2", "SVIL", "PDE7B",  "CYTH3",
        "RAPGEF6", "PRPSAP1", "HIPK2", "SPECC1", "SLK",
        "PTPDC1", "ZDHHC8"
    ]

    def match_genes_case_insensitive(gene_list, adata):
        var_map = {g.upper(): g for g in adata.var_names}
        used = []
        missing = []

        for g in gene_list:
            if g.upper() in var_map:
                used.append(var_map[g.upper()])
            else:
                missing.append(g)

        return used, missing

    NB_genes_use, NB_genes_missing = match_genes_case_insensitive(NB_module, adata)

    print("NB genes used:", len(NB_genes_use))
    print(NB_genes_use)

    print("NB genes missing:", len(NB_genes_missing))
    print(NB_genes_missing)

    require_score_genes(NB_genes_use, "NB")

    sc.tl.score_genes(
        adata,
        gene_list=NB_genes_use,
        score_name="NB_Module_score",
        ctrl_size=50,
        random_state=0,
        use_raw=False
    )

    adata.obs["NB_Module_score"].describe()

    adata.obs["NB_Module_score_pos"] = adata.obs["NB_Module_score"].copy()
    adata.obs.loc[adata.obs["NB_Module_score_pos"] <= 0, "NB_Module_score_pos"] = None

    sc.pl.spatial(
        adata,
        color="NB_Module_score_pos",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )

    print(adata.obs[["NB_Module_score_pos", "NSC_Module_score_pos", "IMN_Module_score_pos"]])

    adata.obs["NB_Module_score_pos"] = adata.obs["NB_Module_score"].copy()
    adata.obs.loc[adata.obs["NB_Module_score_pos"] <= 0, "NB_Module_score_pos"] = None

    sc.pl.spatial(
        adata,
        color="NB_Module_score_pos",
        cmap="GnBu",
        spot_size=150,
        na_color="black"
    )

    adata.obs["NB_Module_score_pos"] = adata.obs["NB_Module_score"].copy()
    adata.obs.loc[adata.obs["NB_Module_score_pos"] <= 0, "NB_Module_score_pos"] = None

    sc.pl.spatial(
        adata,
        color="NB_Module_score_pos",
        cmap="magma",
        spot_size=150,
        na_color="black",
        save="_NB_Module_score_pos.pdf"
    )

    adata

    sc.pl.spatial(
        adata,
        color="NSC_Module_score_pos",
        cmap="magma",
        spot_size=150,
        na_color="black",
        save="_NSC_Module_score_pos.pdf"
    )

    sc.pl.spatial(
        adata,
        color="IMN_Module_score_pos",
        cmap="magma",
        spot_size=150,
        na_color="black",
        save="_IMN_Module_score_pos.pdf"
    )

    import numpy as np
    import pandas as pd
    from scipy.stats import chi2_contingency, norm
    import seaborn as sns
    import matplotlib.pyplot as plt

    modules = [
        "NB_Module_score_pos",
        "NSC_Module_score_pos",
        "IMN_Module_score_pos"
    ]

    for m in modules:
        adata.obs[m + "_high"] = adata.obs[m] > adata.obs[m].quantile(0.8)

    results = {}

    for m in modules:
        table = pd.crosstab(
            adata.obs["simplified_annotated_spatial_leiden"],
            adata.obs[m + "_high"]
        )

        chi2, p, dof, expected = chi2_contingency(table)

        residuals = (table - expected) / np.sqrt(expected)

        z = residuals[True]

        pvals = 1 - norm.cdf(z)

        p_adj = pvals * len(pvals)

        results[m] = pd.DataFrame({
            "z_score": z,
            "pval": pvals,
            "p_adj": p_adj
        })

    import numpy as np
    import pandas as pd
    import seaborn as sns
    import matplotlib.pyplot as plt

    modules = [
        "NB_Module_score_pos",
        "NSC_Module_score_pos",
        "IMN_Module_score_pos"
    ]

    z_mat = pd.DataFrame({
        m: results[m]["z_score"]
        for m in modules
    })

    p_mat = pd.DataFrame({
        m: results[m]["p_adj"]
        for m in modules
    })

    heatmap_mat = pd.DataFrame({
        m: results[m]["z_score"]
        for m in modules
    })

    def get_star(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        else:
            return ""

    star_mat = p_mat.apply(lambda column: column.map(get_star))

    z_plot = z_mat.T
    p_plot = p_mat.T
    star_plot = star_mat.T

    plt.figure(figsize=(6, 3))

    ax = sns.heatmap(
        z_plot,
        cmap="GnBu",

        linewidths=0.5,
        linecolor="white"
    )

    for i in range(z_plot.shape[0]):
        for j in range(z_plot.shape[1]):

            star = star_plot.iloc[i, j]

            if star != "":
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    star,
                    ha="center",
                    va="center",
                    color="black",
                    fontsize=12,
                    fontweight="bold"
                )

    plt.xlabel("Leiden cluster")
    plt.ylabel("Module")
    plt.title("Module enrichment (z-score + significance)")

    plt.tight_layout()
    plt.savefig(
        "Module enrichment (z-score + significance).pdf",
        format="pdf",
        bbox_inches="tight"
    )
    plt.show()

    plt.close()

    fig =plt.figure(figsize=(6, 3))

    ax = sns.heatmap(
        z_plot,
        cmap="magma",
        linewidths=0.5,
        linecolor="white"
    )

    for i in range(z_plot.shape[0]):
        for j in range(z_plot.shape[1]):

            star = star_plot.iloc[i, j]

            if star != "":
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    star,
                    ha="center",
                    va="center",
                    color="black",
                    fontsize=12,
                    fontweight="bold"
                )

    plt.xlabel("Leiden cluster")
    plt.ylabel("Module")
    plt.title("Module enrichment (z-score + significance)")

    plt.tight_layout()
    fig.savefig("heatmap.pdf", bbox_inches="tight")
    plt.show()

    plt.figure(figsize=(7, 6))

    ax = sns.heatmap(
        z_plot,
        cmap="RdBu_r",
        center=0,
        linewidths=0.5,
        linecolor="white"
    )

    for i in range(z_plot.shape[0]):
        for j in range(z_plot.shape[1]):

            star = star_plot.iloc[i, j]

            if star != "":
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    star,
                    ha="center",
                    va="center",
                    color="black",
                    fontsize=12,
                    fontweight="bold"
                )

    plt.xlabel("Leiden cluster")
    plt.ylabel("Module")
    plt.title("Module enrichment (z-score + significance)")

    plt.tight_layout()
    plt.show()

    plt.figure(figsize=(7, 6))

    ax = sns.heatmap(
        z_mat.T,
        cmap="RdBu_r",
        center=0,
        linewidths=0.5,
        linecolor="white"
    )

    for i in range(z_mat.shape[1]):
        for j in range(z_mat.shape[0]):
            star = star_plot.iloc[i, j]
            if star != "":
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    star,
                    ha="center",
                    va="center",
                    color="black",
                    fontsize=12,
                    fontweight="bold"
                )

    plt.xlabel("Leiden cluster")
    plt.ylabel("Module")
    plt.title("Module enrichment (z-score + significance)")

    plt.tight_layout()
    plt.show()

    plt.figure(figsize=(6, 6))

    sns.heatmap(
        heatmap_mat.T,
        cmap="RdBu_r",
        center=0,
        linewidths=0.5,
        linecolor="white"
    )

    plt.xlabel("Leiden cluster")
    plt.ylabel("Module")
    plt.title("Over-enrichment (Standardized Residual Z-score)")

    plt.tight_layout()
    plt.show()

    import pandas as pd
    import seaborn as sns
    import matplotlib.pyplot as plt

    df = adata.obs[[
        "simplified_annotated_spatial_leiden",
        "NB_Module_score_pos",
        "NSC_Module_score_pos",
        "IMN_Module_score_pos"
    ]].copy()

    group_mean = df.groupby("simplified_annotated_spatial_leiden").mean()

    group_mean = group_mean.sort_index()

    plt.figure(figsize=(6, 8))

    sns.heatmap(
        group_mean.T,
        cmap="RdBu_r",
        center=0,
        linewidths=0.5,
        linecolor="white"
    )

    plt.title("Module Score Mean Heatmap")
    plt.xlabel("Cluster (Leiden)")
    plt.ylabel("Module Scores")

    plt.tight_layout()
    plt.show()

    sc.pl.spatial(
        adata,
        color="SLIT1",
        cmap="magma",
        spot_size=150,
        na_color="black"
    )
