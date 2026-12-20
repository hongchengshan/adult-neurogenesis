from collections.abc import Mapping
from pathlib import Path
import re


def normalize_cell_name(value):
    value = re.sub(r"_+chicken_brain$", "", str(value))
    return re.sub(r"_+$", "", value)


def normalized_names(values):
    result = [normalize_cell_name(value) for value in values]
    if len(set(result)) != len(result):
        raise ValueError("Barcode normalization creates duplicate cell names.")
    return result


def normalize_cistopic_names(cistopic_obj):
    cistopic_obj.cell_names = normalized_names(cistopic_obj.cell_names)
    model = getattr(cistopic_obj, "selected_model", None)
    if model is not None:
        model.cell_topic.columns = normalized_names(model.cell_topic.columns)
    cell_data = getattr(cistopic_obj, "cell_data", None)
    if cell_data is not None:
        cell_data.index = normalized_names(cell_data.index)
    for frame in (getattr(cistopic_obj, "projections", None) or {}).get("cell", {}).values():
        frame.index = normalized_names(frame.index)
    return cistopic_obj


def load_menr_result(returned, save_path, loader):
    if returned is None:
        path = Path(save_path) / "menr.pkl"
        if not path.is_file():
            raise FileNotFoundError(f"run_pycistarget did not create its expected result: {path}")
        with path.open("rb") as stream:
            returned = loader(stream)
    if not isinstance(returned, Mapping) or not returned:
        raise ValueError("Motif enrichment must be a nonempty mapping.")
    return returned


def rebuild_menr(save_path, loader):
    result = {}
    for path in sorted(Path(save_path).glob("*.pkl")):
        if not path.stem.startswith(("CTX_", "DEM_")):
            continue
        with path.open("rb") as stream:
            result[path.stem] = loader(stream)
    if not result:
        raise FileNotFoundError(f"No CTX_*/DEM_* partial motif results in {save_path}")
    return result


def iter_tf_regions(region_set):
    if not isinstance(region_set, Mapping):
        raise TypeError("Cistrome Region_set must be a mapping.")
    for key, value in region_set.items():
        if isinstance(value, Mapping):
            yield from iter_tf_regions(value)
        else:
            if value is None or isinstance(value, (str, bytes)):
                raise TypeError(f"Regions for {key!r} must be a collection of region names.")
            yield key, list(value)


def regulon_records(value):
    records = list(value.values()) if isinstance(value, Mapping) else list(value)
    required = {"transcription_factor", "genes", "regions"}
    for index, record in enumerate(records):
        if not isinstance(record, Mapping) or not required.issubset(record):
            raise TypeError(
                f"simple_eRegulons record {index} must have {sorted(required)}; "
                "triplet DataFrames belong in simple_eRegulon_triplets."
            )
    return records


def ensure_grouping_columns(scplus_obj, variables):
    metadata = scplus_obj.metadata_cell
    for name in variables:
        if name in metadata.columns:
            continue
        source = f"{name}_celltype_final"
        if source not in metadata.columns:
            raise KeyError(
                f"Grouping column {name!r} is missing, as is its explicit "
                f"cell-type source {source!r}. Available columns: {list(metadata.columns)}"
            )
        print(f"Grouping alias: {name} <- {source}")
        metadata[name] = metadata[source].copy()


def require_nonempty(value, description):
    if len(value) == 0:
        raise ValueError(f"No {description}. Inspect the input data and preceding results; no thresholds were relaxed.")
    return value


def prepare_custom_search_space(scplus_obj):
    import pandas as pd
    import pyranges as pr
    from scenicplus.enhancer_to_gene import get_search_space
    GTF_PATH = "/data/work/scenic/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf"
    FAI_PATH = "/data/work/scenic/Gallus_gallus.GRCg6a.fa.fai"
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

    return pr_annot, pr_chromsizes


def ensure_original_tf_file(target):
    path = Path(target)
    if not path.is_file():
        source = Path(__file__).with_name("chicken_tfs.txt")
        if not source.is_file():
            raise FileNotFoundError(f"Missing original TF list: {path}; bundled copy: {source}")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(source.read_bytes())
        print(f"Copied the unchanged supplied TF list to {path}")
    if not path.read_text().strip():
        raise ValueError(f"The original TF list is empty: {path}")
    return str(path)
