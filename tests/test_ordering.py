"""The networks handed to graph-tool must not depend on input order or hashing."""
import networkx as nx
import pandas as pd

from conftest import needs_full_env

pytestmark = needs_full_env


def _hits(rows):
    columns = ["Query accession", "Target accession", "Sequence identity", "Length",
               "Mismatches", "Gap openings", "Query start", "Query end",
               "Target start", "Target end", "E-value", "Bit score"]
    return pd.DataFrame([[q, t, 90, 300, 5, 0, 1, 300, 1, 300, 1e-30, b] for q, t, b in rows],
                        columns=columns)


def _network(hits):
    from virnest.VirNest import Construct_Network

    builder = Construct_Network(hits, treshold=1, min_prot_per_component=1)
    df = builder.create_df_net(hits)
    graph = builder.add_nodes_to_the_net_nx_object(df)
    return builder.add_edges_to_the_net_nx_object(df, graph)


def test_ordered_subgraph_sorts_nodes_and_edges():
    from virnest.VirNest import Network_clustering

    graph = nx.Graph()
    graph.add_edge("p3", "p1", weight=2.0)
    graph.add_edge("p2", "p3", weight=5.0)
    graph.add_edge("p9", "p8", weight=1.0)

    sub = Network_clustering.ordered_subgraph(graph, {"p3", "p2", "p1"})

    assert list(sub.nodes()) == ["p1", "p2", "p3"]
    assert list(sub.edges()) == [("p1", "p3"), ("p2", "p3")]
    assert sub["p1"]["p3"]["weight"] == 2.0


def test_network_does_not_depend_on_hit_order():
    rows = [("a", "b", 100.0), ("b", "a", 120.0), ("b", "c", 80.0), ("c", "d", 90.0)]

    forward = _network(_hits(rows))
    backward = _network(_hits(rows[::-1]))

    assert list(forward.nodes()) == list(backward.nodes()) == ["a", "b", "c", "d"]
    assert list(forward.edges(data=True)) == list(backward.edges(data=True))
