"""Optional second check of the exports using NetworkX, NumPy and igraph."""
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np


for label in 'ABCDE':
    path = Path(__file__).with_name(f'srg672_183_{label}.g6')
    graph = nx.read_graph6(path)
    a = nx.to_numpy_array(graph, dtype=np.int32)
    if (a.shape != (672,672) or a.trace() or not np.all(a == a.T)
            or not np.all(a.sum(axis=1) == 183)
            or not np.array_equal(a @ a, 135*np.eye(672,dtype=np.int32) + 6*a + 48)):
        raise ValueError(path.name)
    g = ig.Graph(672, list(graph.edges()))
    order = g.count_automorphisms()
    print(path.name, "matrix identity verified, automorphism group order", order)
