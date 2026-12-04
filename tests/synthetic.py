"""Small synthetic protein network with planted structure, for fast tests."""
from pathlib import Path

import numpy as np
import pandas as pd

N_GROUPS = 4             # groups of related contigs
CONTIGS_PER_GROUP = 12
FAMILIES_PER_GROUP = 15  # protein families specific to a group
SHARED_FAMILIES = 4      # protein families found across all groups
FAMILY_PRESENCE = 0.7    # chance that a contig carries a given family of its group


def make_network(out_dir: Path, seed: int = 0) -> tuple[Path, Path]:
    """Write a 12-column .m8 hit file and a protein-to-contig mapping CSV."""
    rng = np.random.default_rng(seed)
    proteins = []  # (protein_id, contig_id, family)
    for g in range(N_GROUPS):
        for c in range(CONTIGS_PER_GROUP):
            contig = f"g{g}_contig{c:02d}"
            families = [f"g{g}_fam{f:02d}" for f in range(FAMILIES_PER_GROUP)
                        if rng.random() < FAMILY_PRESENCE]
            families += [f"shared_fam{f}" for f in range(SHARED_FAMILIES) if rng.random() < 0.3]
            proteins += [(f"{contig}_{i + 1}", contig, fam) for i, fam in enumerate(families)]
    mapping = pd.DataFrame(proteins, columns=["protein_id", "contig_id", "family"])

    hits = []
    for _, members in mapping.groupby("family"):
        ids = members["protein_id"].tolist()
        for a in ids:
            for b in ids:
                bit = 550.0 if a == b else float(rng.uniform(80, 400))
                hits.append([a, b, 90.0, 300, 5, 0, 1, 300, 1, 300, 1e-30, round(bit, 1)])
    m8 = pd.DataFrame(hits)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    network, mapping_csv = out_dir / "network.m8", out_dir / "mapping.csv"
    m8.to_csv(network, sep="\t", header=False, index=False)
    mapping[["protein_id", "contig_id"]].to_csv(mapping_csv, index=False)
    return network, mapping_csv
