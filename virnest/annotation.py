from __future__ import annotations

import re
from pathlib import Path
from typing import Dict

import pandas as pd


def load_reference_taxonomy(taxonomy_csv: str, reference_prefix: str = "REFSEQ|") -> pd.DataFrame:
    tax = pd.read_csv(taxonomy_csv)
    tax = tax.rename(columns={"Organism/Name": "organism_name"})
    # New format (INPHARED): explicit contig_id column holds the accession, matching protein2contig.
    # Legacy format (vConTACT2 v211): no contig_id column; organism name was used as contig ID.
    if "contig_id" in tax.columns:
        tax["contig_id"] = reference_prefix + tax["contig_id"].astype(str)
    else:
        tax["contig_id"] = reference_prefix + tax["organism_name"].astype(str)
    return tax[["contig_id", "organism_name", "kingdom", "phylum", "class", "order", "family", "genus", "origin"]]


def annotate_votu_df(votu_df: pd.DataFrame, taxonomy_df: pd.DataFrame) -> pd.DataFrame:
    out = votu_df.reset_index().rename(columns={"index": "contig_id"})
    out = out.merge(taxonomy_df, on="contig_id", how="left")
    out["is_reference"] = out["contig_id"].str.startswith("REFSEQ|")
    return out


def read_abundance_matrix(path: Path) -> pd.DataFrame:
    """
    Read an abundance matrix from CSV or TSV (optionally gzipped).
    Returns the matrix as-is (orientation auto-detected by the caller).
    """
    path_str = str(path)
    is_gz = path_str.endswith(".gz")
    is_tsv = ".tsv" in path_str
    sep = "\t" if is_tsv else ","
    compression = "gzip" if is_gz else None
    return pd.read_csv(path, sep=sep, index_col=0, compression=compression)


def aggregate_votu_abundance(
    votu_df: pd.DataFrame,
    abundance_path: Path,
) -> Dict[str, pd.DataFrame]:
    """
    Aggregate per-contig abundance to vOTU level for each hierarchy level.

    Parameters
    ----------
    votu_df : plain vOTU hierarchy DataFrame — contig_id as index, lev0/lev1/… as columns
              (read from vOTU_DF_treshold_*.csv.gz with index_col=0).
    abundance_path : path to the raw abundance matrix (CSV or TSV, optionally .gz).
                     Accepts both samples × contigs and contigs × samples orientations.

    Returns
    -------
    Dict mapping level name (e.g. "lev0") to a samples × vOTUs abundance DataFrame.
    """
    raw = read_abundance_matrix(abundance_path)

    level_cols = [c for c in votu_df.columns if c.startswith("lev") and c != "lev_root"]
    contig_ids = set(votu_df.index)

    # Viral prediction tools (VirSorter, VIBRANT) append -cat_N to contig headers.
    # Build a normalised→original mapping so we can match abundance files that
    # retain the raw assembler contig names.
    hier_index = votu_df.index
    stripped_ids = set(hier_index.str.replace(r"-cat_\d+$", "", regex=True))
    effective_ids = contig_ids | stripped_ids  # union covers both cases

    # Auto-detect orientation using effective (possibly stripped) IDs.
    match_rows = len(effective_ids & set(raw.index))
    match_cols = len(effective_ids & set(raw.columns))
    abund = raw.T if match_cols > match_rows else raw   # normalise to contigs × samples

    # If direct match fails, rename hierarchy index to stripped form.
    direct_overlap = len(contig_ids & set(abund.index))
    if direct_overlap == 0:
        id_map = {orig: norm
                  for orig, norm in zip(hier_index,
                                        hier_index.str.replace(r"-cat_\d+$", "", regex=True))
                  if norm in abund.index}
        votu_norm = votu_df.rename(index=id_map)
        # A single physical contig can appear as -cat_4 and -cat_5 etc.;
        # after renaming they share the same stripped ID — keep the first.
        votu_norm = votu_norm[~votu_norm.index.duplicated(keep="first")]
    else:
        votu_norm = votu_df

    results: Dict[str, pd.DataFrame] = {}
    for level in level_cols:
        mapping = votu_norm[level].dropna()          # contig_id → vOTU label
        common = mapping.index.intersection(abund.index)
        if len(common) == 0:
            continue
        sub = abund.loc[common].copy()
        sub["_votu"] = mapping.loc[common].values
        agg = sub.groupby("_votu").sum()
        results[level] = agg.T  # → samples × vOTUs

    return results
