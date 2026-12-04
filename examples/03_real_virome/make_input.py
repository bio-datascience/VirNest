"""Create the small input of Example 3 from the full IBD virome (provenance script).

The committed files in examples/03_real_virome/data/ were produced with this script;
you do not need to run it to run the example. It needs the full IBD input of the
manuscript analysis (Norman et al. 2015, ENA PRJEB7772, contigs assembled with
ViroProfiler), which is not part of this repository:

    python examples/03_real_virome/make_input.py \
        IBD_virus.fasta abundance_contigs.tsv.gz vOTU_DF_treshold_0.1.csv.gz

Selection: all contigs of two V-R 2 groups (lev2) of an archived VirNest-MG run
(vConTACT2 protein network, t = 0.1). The two groups belong to different V-R 3
groups, so the example contains both closely and distantly related contigs.
Samples: the 20 samples with the largest total abundance of the selected contigs.
"""
import gzip
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

SELECTED_GROUPS = {"lev2": ("vOTU_lev2_96", "vOTU_lev2_159")}
N_SAMPLES = 20
OUT_DIR = Path(__file__).resolve().parent / "data"


def select_contigs(votu_table: str, fasta_ids: set[str]) -> pd.DataFrame:
    """Contigs of the selected groups that are present in the FASTA file."""
    votu = pd.read_csv(votu_table, index_col=0)
    is_selected = pd.concat([votu[lev].isin(groups) for lev, groups in SELECTED_GROUPS.items()], axis=1).any(axis=1)
    chosen = votu[is_selected]
    return chosen[chosen.index.isin(fasta_ids)][["lev0", "lev1", "lev2", "lev3"]]


def main(fasta: str, abundance: str, votu_table: str) -> None:
    records = {rec.id: rec for rec in SeqIO.parse(fasta, "fasta")}
    groups = select_contigs(votu_table, set(records))
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    with gzip.open(OUT_DIR / "contigs.fasta.gz", "wt") as handle:
        SeqIO.write([records[c] for c in groups.index], handle, "fasta")

    table = pd.read_csv(abundance, sep="\t", index_col=0)
    table = table.loc[table.index.intersection(groups.index)]
    top_samples = table.sum(axis=0).sort_values(ascending=False).index[:N_SAMPLES]
    table[sorted(top_samples)].rename_axis("contig_id").to_csv(OUT_DIR / "abundance.tsv.gz", sep="\t", compression="gzip")

    groups.rename_axis("contig_id").to_csv(OUT_DIR / "source_groups.csv")
    print(f"{len(groups)} contigs, {len(top_samples)} samples written to {OUT_DIR}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
