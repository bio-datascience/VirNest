"""
Taxonomy transfer from co-clustered references, following vConTACT2's reading:
a genus is claimed only from the finest level (same genus-scale group), a family
only up to the family-scale level, higher ranks from any level.
"""
import pandas as pd
import pytest

from conftest import needs_full_env

pytestmark = needs_full_env

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus"]


def _row(contig, levels, taxonomy=None):
    reference = contig.startswith("REFSEQ|")
    taxonomy = taxonomy or {}
    row = {"contig_id": contig, **{f"lev{i}": v for i, v in enumerate(levels)}, "lev_root": "root"}
    row.update({rank: taxonomy.get(rank) for rank in RANKS})
    row.update({"organism_name": contig if reference else None, "origin": None,
                "is_reference": reference})
    return row


def _lineage(genus, family, order="Caudovirales"):
    return {"kingdom": "Heunggongvirae", "phylum": "Uroviricota", "class": "Caudoviricetes",
            "order": order, "family": family, "genus": genus}


@pytest.fixture
def annotated():
    rows = [
        # q1 shares its finest group with two references of the same genus
        _row("REFSEQ|r1", ["a0", "a1", "a2", "a3", "a4"], _lineage("G1", "F1")),
        _row("REFSEQ|r2", ["a0", "a1", "a2", "a3", "a4"], _lineage("G1", "F1")),
        _row("q1",        ["a0", "a1", "a2", "a3", "a4"]),
        # q2 meets references only at lev2: family yes, genus no
        _row("REFSEQ|r3", ["b0", "b1", "b2", "b3", "b4"], _lineage("G2", "F2")),
        _row("REFSEQ|r4", ["c0", "c1", "b2", "b3", "b4"], _lineage("G3", "F2")),
        _row("q2",        ["d0", "d1", "b2", "b3", "b4"]),
        # q3 meets references only at lev4: order yes, family and genus no
        _row("REFSEQ|r5", ["e0", "e1", "e2", "e3", "z4"], _lineage("G4", "F4", order="O4")),
        _row("q3",        ["f0", "f1", "f2", "f3", "z4"]),
        # q4 shares lev0 with three references that disagree on the genus
        _row("REFSEQ|r6", ["g0", "g1", "g2", "g3", "g4"], _lineage("G5", "F5")),
        _row("REFSEQ|r7", ["g0", "g1", "g2", "g3", "g4"], _lineage("G5", "F5")),
        _row("REFSEQ|r8", ["g0", "g1", "g2", "g3", "g4"], _lineage("G6", "F5")),
        _row("q4",        ["g0", "g1", "g2", "g3", "g4"]),
        # q5 never meets a reference
        _row("q5",        ["h0", "h1", "h2", "h3", "h4"]),
    ]
    return pd.DataFrame(rows)


def _by_contig(result):
    return result.set_index("contig_id")


def test_genus_and_family_from_the_finest_level(annotated):
    from virnest.annotation import majority_vote_taxonomy

    q1 = _by_contig(majority_vote_taxonomy(annotated)).loc["q1"]

    assert (q1["genus"], q1["genus_level"], q1["genus_agreement"]) == ("G1", 0, 1.0)
    assert (q1["family"], q1["family_level"]) == ("F1", 0)


def test_no_genus_from_coarser_levels(annotated):
    from virnest.annotation import majority_vote_taxonomy

    q2 = _by_contig(majority_vote_taxonomy(annotated)).loc["q2"]

    assert pd.isna(q2["genus"]) and pd.isna(q2["genus_level"])
    assert (q2["family"], q2["family_level"], q2["family_agreement"]) == ("F2", 2, 1.0)


def test_no_family_above_the_family_level(annotated):
    from virnest.annotation import majority_vote_taxonomy

    q3 = _by_contig(majority_vote_taxonomy(annotated)).loc["q3"]

    assert pd.isna(q3["genus"]) and pd.isna(q3["family"])
    assert (q3["order"], q3["order_level"]) == ("O4", 4)


def test_agreement_reports_disagreeing_references(annotated):
    from virnest.annotation import majority_vote_taxonomy

    q4 = _by_contig(majority_vote_taxonomy(annotated)).loc["q4"]

    assert q4["genus"] == "G5"
    assert q4["genus_agreement"] == pytest.approx(2 / 3)


def test_contigs_without_references_are_left_out(annotated):
    from virnest.annotation import majority_vote_taxonomy

    result = majority_vote_taxonomy(annotated)

    assert "q5" not in set(result["contig_id"])
    assert not result["contig_id"].str.startswith("REFSEQ|").any()


def test_rank_levels_can_be_changed(annotated):
    from virnest.annotation import majority_vote_taxonomy

    result = majority_vote_taxonomy(annotated, rank_max_level={"genus": 2, "family": 3})

    q2 = _by_contig(result).loc["q2"]
    assert q2["genus_level"] == 2
    assert q2["genus_agreement"] == pytest.approx(0.5)


def test_ties_are_broken_alphabetically_whatever_the_row_order(annotated):
    from virnest.annotation import majority_vote_taxonomy

    tie = pd.DataFrame([
        _row("REFSEQ|r9", ["k0", "k1", "k2", "k3", "k4"], _lineage("G8", "F8")),
        _row("REFSEQ|r10", ["k0", "k1", "k2", "k3", "k4"], _lineage("G7", "F8")),
        _row("q6", ["k0", "k1", "k2", "k3", "k4"]),
    ])

    for table in (tie, tie.iloc[::-1]):
        q6 = _by_contig(majority_vote_taxonomy(table)).loc["q6"]
        assert (q6["genus"], q6["genus_agreement"]) == ("G7", 0.5)
