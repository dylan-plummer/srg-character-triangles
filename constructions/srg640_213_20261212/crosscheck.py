"""Optional independent matrix and automorphism checks."""
from pathlib import Path
import igraph as ig
import networkx as nx
import numpy as np

for label in 'ABCD':
    path = Path(__file__).with_name(f'srg640_213_{label}.g6')
    graph = nx.read_graph6(path)
    a = nx.to_numpy_array(graph, dtype=np.int32)
    eye = np.eye(640, dtype=np.int32)
    if (a.shape != (640,640) or a.trace() or not np.all(a == a.T)
            or not np.all(a.sum(axis=1) == 213)
            or not np.array_equal(a @ a, 143*eye + 2*a + 70)):
        raise ValueError(path.name)
    b = 1 - a - eye
    if not np.array_equal(b @ b, 140*eye - 4*b + 286):
        raise ValueError("Complement")
    print(path.name, "PASS matrix identities for graph and complement", flush=True)
    order = ig.Graph(640, list(graph.edges())).count_automorphisms()
    print("  Bliss automorphism group order", order, flush=True)
