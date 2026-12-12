"""Clique numbers (Cliquer via igraph) and 4-clique counts (common-neighborhood edge counts) of the 640 witnesses."""
import pathlib, numpy as np, networkx as nx, igraph as ig
from multiprocessing import Pool
C = pathlib.Path(__file__).resolve().parent.parent / 'constructions'
FILES = [C / d / f'{d[:10]}_{c}.g6' for d in ('srg640_210_20261212', 'srg640_213_20261212') for c in 'ABCD']
def om(p):
    G = nx.from_graph6_bytes(p.read_bytes().strip())
    A = nx.to_numpy_array(G, nodelist=range(640), dtype=np.int64)
    k4 = 0
    for u, v in G.edges():
        N = np.flatnonzero(A[u] & A[v]); k4 += int(A[np.ix_(N, N)].sum()) // 2
    assert k4 % 6 == 0
    return p.name, ig.Graph(640, list(G.edges())).clique_number(), k4 // 6
if __name__ == '__main__':
    with Pool(7) as pool:
        for r in pool.imap(om, FILES): print(*r, flush=True)
