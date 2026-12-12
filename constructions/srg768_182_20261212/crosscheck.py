"""Optional second check of the exports using NetworkX, NumPy and igraph."""
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np


for label in 'ABC':
    path = Path(__file__).with_name(f'srg768_182_{label}.g6')
    graph = nx.read_graph6(path)
    a = nx.to_numpy_array(graph, dtype=np.int32)
    if (a.shape != (768,768) or a.trace() or not np.all(a == a.T)
            or not np.all(a.sum(axis=1) == 182)
            or not np.array_equal(a @ a, 140*np.eye(768,dtype=np.int32) + 4*a + 42)):
        raise ValueError(path.name)
    order = ig.Graph(768, list(graph.edges())).count_automorphisms()
    print(path.name, "matrix identity verified, automorphism group order", order)
