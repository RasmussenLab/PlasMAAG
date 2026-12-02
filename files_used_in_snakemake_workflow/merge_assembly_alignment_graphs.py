import os
import pickle
import time
import gc


import numpy as np
import networkx as nx
import argparse
from git_commit import get_git_commit


def merge_graphs(graphs_list):

    merged_graph = nx.Graph()

    for graph in graphs_list:
        merged_graph.add_edges_from(graph.edges(data=True))

    return merged_graph

def merge_streaming(graph_files, out_path):
    """
    Efficiently merge NetworkX graphs by loading each graph
    one at a time, extracting edges, and immediately deleting
    the temporary graph to free memory.
    """
    merged_graph = nx.Graph()
    for f_i,f in enumerate(graph_files):
        print(f"Loading: {f}")
        t0 = time.time()
        with open(f, "rb") as handle:
            g = pickle.load(handle)

        print(f" {f_i}/{len(graph_files)} Loaded in {time.time() - t0:.2f}s, adding edges…")

        if f_i == len(graph_files) - 1:
            shared = sum(node in merged_graph for node in g)
            print(f"Assembly nodes with edges: {len(merged_graph):,}")
            print(f"Alignment nodes: {len(g):,}")
            print(f"Nodes in both: {shared:,}")
        merged_graph.add_edges_from(g.edges(data=True))

        # Free memory from the temporary graph
        del g
        gc.collect()

    print("All files merged. Saving result…")
    with open(out_path, "wb") as handle:
        pickle.dump(merged_graph, handle)

    print(f"Merged graph: {merged_graph.number_of_nodes()} nodes, {merged_graph.number_of_edges()} edges")

    return merged_graph


if __name__ == "__main__":
    # Initialize the parser
    parser = argparse.ArgumentParser(
        description="Merge networkx graph files from assembly graph samples and from alignment graph."
    )

    # Add optional arguments with `--flags`
    parser.add_argument(
        "--graphs_assembly",
        required=True,
        nargs="+",
        help="Path to the graphs generated from the assembly graphs.",
    )
    parser.add_argument(
        "--graph_alignment",
        required=True,
        type=str,
        help="Path to the graph generated from the alignment of contigs.",
    )

    parser.add_argument(
        "--out",
        dest="outfile",
        required=True,
        type=str,
        help="File where the merged networkx graph file will be stored.",
    )
    # Parse the arguments
    args = parser.parse_args()

    ## Print git commit so we can debug    
    commit_hash = get_git_commit(os.path.abspath(__file__))
    print(f"Git commit hash: {commit_hash}")

    print(args)

    graph_files = args.graphs_assembly + [args.graph_alignment]

    merge_streaming(graph_files, args.outfile)