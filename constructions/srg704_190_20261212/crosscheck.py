"""Optional second check of the exports using NetworkX, NumPy and igraph."""
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np


for label in 'AB':
    path = Path(__file__).with_name(f'srg704_190_{label}.g6')
    graph = nx.read_graph6(path)
    a = nx.to_numpy_array(graph, dtype=np.int32)
    if (a.shape != (704,704) or a.trace() or not np.all(a == a.T)
            or not np.all(a.sum(axis=1) == 190)
            or not np.array_equal(a @ a, 140*np.eye(704,dtype=np.int32) + 4*a + 50)):
        raise ValueError(path.name)
    g = ig.Graph(704, list(graph.edges()))
    order = g.count_automorphisms()
    print(label, "clique number", g.clique_number())
    print(path.name, "matrix identity verified, automorphism group order", order)
