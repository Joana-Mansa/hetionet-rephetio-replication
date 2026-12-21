"""Filter Hetionet down to the 14 clinically relevant metaedges.

Reports the node and edge counts of the resulting subgraph.
"""
import pandas as pd

from config import CLINICAL_METAEDGES, EDGES_TSV, NODES_TSV


def filter_subgraph():
    nodes = pd.read_csv(NODES_TSV, sep="\t")
    edges = pd.read_csv(EDGES_TSV, sep="\t")

    edges_sub = edges[edges.metaedge.isin(CLINICAL_METAEDGES)]
    used = set(edges_sub.source) | set(edges_sub.target)
    nodes_sub = nodes[nodes.id.isin(used)]
    return nodes_sub, edges_sub


if __name__ == "__main__":
    n, e = filter_subgraph()
    print(f"{len(n)} nodes, {len(e)} edges")
