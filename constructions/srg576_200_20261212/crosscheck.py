"""Independent library import, integer matrix identity, and automorphism test."""
import networkx as nx
import numpy as np
import igraph as ig
from pathlib import Path
import sys

for path in (list(map(Path, sys.argv[1:])) or sorted(Path(".").glob("*.g6"))):
    A = nx.to_numpy_array(nx.read_graph6(path), dtype=np.int32)
    assert A.shape == (576,576)
    assert np.array_equal(A, A.T) and not A.diagonal().any()
    assert np.all(A.sum(axis=1) == 200)
    I = np.eye(576,dtype=np.int32)
    assert np.array_equal(A@A, 128*I - 8*A + 72)
    B = 1-I-A
    assert np.all(B.sum(axis=1) == 375)
    assert np.array_equal(B@B, 135*I + 6*B + 240)
    for v in range(16):
        p = np.arange(576)^v
        assert np.array_equal(A[p][:,p], A)
    g = ig.Graph.Adjacency(A.tolist(), mode="undirected")
    order = g.count_automorphisms()
    print(path, "both matrix identities passed, |Aut| =", order, flush=True)
