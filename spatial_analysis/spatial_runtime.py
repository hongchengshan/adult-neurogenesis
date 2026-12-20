def join_spatial_weights(adata, weights):
    if not adata.obs.index.is_unique or not weights.index.is_unique:
        raise ValueError("Spatial observations and RCTD weights require unique cell identifiers.")
    shared = adata.obs.index.intersection(weights.index)
    if len(shared) == 0:
        raise ValueError("No spatial cell identifiers match the RCTD weights after the original index trimming.")
    aligned = weights.loc[shared]
    result = adata[shared, :].copy()
    overlap = result.obs.columns.intersection(aligned.columns)
    for column in overlap:
        if not result.obs[column].equals(aligned[column]):
            raise ValueError(f"Conflicting existing RCTD column: {column}; provide the intended input table.")

    result.obs = result.obs.join(aligned.drop(columns=overlap), how="left")
    return result


def require_spatial_keys(adata, keys):

    raw = getattr(adata, "raw", None)
    gene_names = raw.var_names if raw is not None else adata.var_names
    missing = [key for key in keys if key not in adata.obs.columns and key not in gene_names]
    if missing:
        raise ValueError(
            "The original spatial plots request unavailable fields: "
            + ", ".join(missing)
            + ". Supply the RCTD table/AnnData containing these exact fields; "
              "no cell type has been substituted or aggregated."
        )


def require_score_genes(genes, module):
    if not genes:
        raise ValueError(f"No genes from the original {module} list occur in the spatial input.")
