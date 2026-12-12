"""Optional second check of the exports using NetworkX, NumPy and igraph."""
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np


for label in 'ABC':
    path = Path(__file__).with_name(f'srg576_250_{label}.g6')
    graph = nx.read_graph6(path)
    a = nx.to_numpy_array(graph, dtype=np.int32)
    if (a.shape != (576,576) or a.trace() or not np.all(a == a.T)
            or not np.all(a.sum(axis=1) == 250)
            or not np.array_equal(a @ a, 140*np.eye(576,dtype=np.int32) - 4*a + 110)):
        raise ValueError(path.name)
    order = ig.Graph(576, list(graph.edges())).count_automorphisms()
    print(path.name, "matrix identity verified, automorphism group order", order)
    if order != (9 if label == "A" else 1):
        raise ValueError("Automorphism order")
    if label == "A":
        sites = np.arange(576)//64
        for dx,dy in [(1,0),(0,1)]:
            image = (sites%3+dx)%3 + 3*((sites//3+dy)%3)
            perm = image*64 + np.arange(576)%64
            if not np.array_equal(a[np.ix_(perm,perm)],a):
                raise ValueError("Site translations")
        print("  Both site translations verified")
    b = 1-a-np.eye(576,dtype=np.int32)
    if not np.array_equal(b@b,143*np.eye(576,dtype=np.int32)+2*b+182):
        raise ValueError("Complement")
    print("  Complement (576,325,184,182) verified")
