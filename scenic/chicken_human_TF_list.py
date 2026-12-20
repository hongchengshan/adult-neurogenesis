#!/usr/bin/env python3

import argparse
from pathlib import Path
import dill
import pandas as pd
import re

SCPLUS_PKL = "/data/work/scenic/scenicplus_intermediate4/scplus_obj.pkl"
MOTIF_ANNOT = "/data/work/scenic/v10nr_clust_public/snapshots/motifs-v10-nr.chicken-m0.00001-o0.0.tbl"
OUT_TF = "/data/work/scenic/chicken_tfs.txt"

def norm(x):
    if pd.isna(x):
        return None
    x = str(x).strip()
    return x if x else None

def split_tokens(x):
    x = norm(x)
    if x is None:
        return []
    x = re.sub(r"[\[\]\(\)\"']", "", x)
    return [p.strip() for p in re.split(r"[;,|/]+|\s+", x) if p.strip()]

def generate_tf_list(scplus_obj, motif_annot=MOTIF_ANNOT, out_tf=OUT_TF):
    gene_set = set([norm(x) for x in scplus_obj.gene_names if norm(x) is not None])

    df = pd.read_csv(motif_annot, sep="\t", comment="#", low_memory=False)

    candidate_cols = [c for c in df.columns if any(k in c.lower() for k in ["gene_name", "tf", "annotation", "ortholog", "motif_similarity"])]
    print("candidate cols:", candidate_cols)

    motif_tfs = set()
    for col in candidate_cols:
        for val in df[col].dropna().astype(str):
            motif_tfs.update(split_tokens(val))

    matched_tfs = sorted(gene_set & motif_tfs)

    if len(matched_tfs) == 0:
        gene_upper_map = {g.upper(): g for g in gene_set}
        matched_tfs = sorted({gene_upper_map[x.upper()] for x in motif_tfs if x.upper() in gene_upper_map})

    Path(out_tf).parent.mkdir(parents=True, exist_ok=True)
    with open(out_tf, "w") as f:
        for tf in matched_tfs:
            f.write(tf + "\n")

    print("n TFs:", len(matched_tfs))
    print("first 30:", matched_tfs[:30])
    print("saved to:", out_tf)

    return matched_tfs


def main():
    parser = argparse.ArgumentParser(description="Generate the original motif-supported chicken TF list.")
    parser.add_argument("--scplus-pkl", default=SCPLUS_PKL,
                        help="SCENIC+ pickle; the notebook path remains the default.")
    args = parser.parse_args()
    with open(args.scplus_pkl, "rb") as stream:
        scplus_obj = dill.load(stream)
    generate_tf_list(scplus_obj)

if __name__ == "__main__":
    main()
