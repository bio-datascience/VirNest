from __future__ import annotations

import re
from pathlib import Path
from typing import Dict

import pandas as pd

# Taxonomy columns suitable for majority-vote assignment (organism_name/origin are RefSeq-specific)
_TAX_COLS = ("kingdom", "phylum", "class", "order", "family", "genus")


def load_reference_taxonomy(taxonomy_csv: str, reference_prefix: str = "REFSEQ|") -> pd.DataFrame:
    if not Path(taxonomy_csv).is_file():
        raise FileNotFoundError(
            f"Reference taxonomy not found: {taxonomy_csv}\n"
            "This file is not shipped with the package. Either point\n"
            "VIRNEST_REFERENCE_DIR at a directory containing it, or run with\n"
            "use_reference=False to skip taxonomy annotation."
        )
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


# Finest-to-coarsest hierarchy level up to which each rank may be transferred.
# As in vConTACT2, a genus is claimed only from the genus-scale group (lev0, the
# paper's V-R 0) and a family only up to the family-scale level (lev3, V-R 3);
# ranks not listed may come from any level.
DEFAULT_RANK_MAX_LEVEL = {"genus": 0, "family": 3}


def _level_index(level: str) -> int:
    return int(level.removeprefix("lev"))


def majority_vote_taxonomy(
    annotated_df: pd.DataFrame,
    rank_max_level: Dict[str, int] | None = None,
) -> pd.DataFrame:
    """
    Transfer taxonomy to query contigs from the RefSeq genomes they co-cluster with.

    For each rank, works from the finest hierarchy level (lev0) to the coarsest
    level allowed for that rank and assigns the most common label among the
    references in the query's cluster at the first level where any reference
    carries that rank.  Following vConTACT2, a rank is never claimed from a level
    coarser than the one matching it: by default a genus only from lev0 and a
    family only up to lev3.  Query contigs that co-cluster with no RefSeq entry
    are excluded from the output.

    Parameters
    ----------
    annotated_df : output of annotate_votu_df — rows for both query and RefSeq entries,
                   columns: contig_id, lev0..lev_root, organism_name, kingdom, phylum,
                   class, order, family, genus, origin, is_reference.
    rank_max_level : coarsest level index from which each rank may be assigned;
                     defaults to DEFAULT_RANK_MAX_LEVEL.

    Returns
    -------
    DataFrame of query-only rows with the vOTU hierarchy and, for each rank, the
    assigned label, ``<rank>_level`` (the level it came from) and
    ``<rank>_agreement`` (the share of references in that cluster with this label).
    """
    max_level = {**DEFAULT_RANK_MAX_LEVEL, **(rank_max_level or {})}
    level_cols = [c for c in annotated_df.columns if c.startswith("lev") and c != "lev_root"]
    tax_cols = [c for c in _TAX_COLS if c in annotated_df.columns]

    ref = annotated_df[annotated_df["is_reference"]]
    query = annotated_df[~annotated_df["is_reference"]].copy()

    for col in tax_cols:
        query[col] = None
        query[f"{col}_level"] = pd.NA
        query[f"{col}_agreement"] = float("nan")

    for col in tax_cols:
        allowed = [lv for lv in level_cols if _level_index(lv) <= max_level.get(col, len(level_cols))]
        for level in allowed:
            ref_votes = ref[[level, col]].dropna(subset=[col])
            if ref_votes.empty:
                continue
            # Most common label per cluster; ties go to the alphabetically first label.
            counts = (ref_votes.groupby([level, col]).size().rename("n").reset_index()
                      .sort_values([level, "n", col], ascending=[True, False, True]))
            top = counts.drop_duplicates(level).set_index(level)
            share = top["n"] / counts.groupby(level)["n"].sum()

            unassigned = query[col].isna()
            clusters = query.loc[unassigned, level]
            hit = clusters.isin(top.index)
            rows = clusters[hit].index
            query.loc[rows, col] = clusters[hit].map(top[col]).values
            query.loc[rows, f"{col}_level"] = _level_index(level)
            query.loc[rows, f"{col}_agreement"] = clusters[hit].map(share).values

    # Drop query contigs that share no cluster with any RefSeq at any allowed level
    has_taxonomy = query[tax_cols].notna().any(axis=1)
    result = query[has_taxonomy].copy()

    return result.drop(columns=["organism_name", "origin"], errors="ignore").reset_index(drop=True)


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
