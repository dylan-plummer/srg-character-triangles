"""Do the automorphism groups of the witnesses preserve the partition into sites? (nauty generators; a group
preserves the partition iff every generator maps each site onto a site)."""
import pathlib, numpy as np, networkx as nx, pynauty
C = pathlib.Path(__file__).resolve().parents[1] / 'constructions'
W = [('srg768_182_20261212', ['srg768_182_A', 'srg768_182_B', 'srg768_182_C'], 64),
     ('srg768_177_20261212', ['extended182', 'srg768_177_A', 'srg768_177_B'], 64),
     ('srg704_190_20261212', ['srg704_190_A', 'srg704_190_B'], 64),
     ('srg672_183_20261212', ['srg672_183_' + c for c in 'ABCDE'], 32)]
for d, names, N in W:
    for nm in names:
        G = nx.from_graph6_bytes((C / d / (nm + '.g6')).read_bytes().strip()); n = G.number_of_nodes()
        g = pynauty.Graph(n, adjacency_dict={v: list(G.neighbors(v)) for v in range(n)})
        gens, s1, s2, orb, norb = pynauty.autgrp(g)
        ok = all(len({p[v] // N for v in range(s * N, (s + 1) * N)}) == 1 for p in gens for s in range(n // N))
        print(f'{nm}: |Aut| = {round(s1 * 10 ** s2)}, generators {len(gens)}, site partition preserved: {ok}', flush=True)
