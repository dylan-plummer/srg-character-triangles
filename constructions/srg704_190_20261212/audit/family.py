# 20 random seeds of the 2^132 family + A, B: srg check, nauty canonical form/|Aut|, K4 total, clique number (igraph, timed).
import sys, os, random, subprocess, hashlib, time, numpy as np, networkx as nx, pynauty, igraph as ig
from multiprocessing import Pool
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sp = sys.argv[1]; N = int(sys.argv[2])
def analyse(path):
    M = nx.to_numpy_array(nx.from_graph6_bytes(open(path, 'rb').read().strip()), nodelist=range(704), dtype=np.int64)
    I = np.eye(704, dtype=np.int64); ok = np.array_equal(M @ M, 140*I + 4*M + 50)
    g = pynauty.Graph(704, adjacency_dict={i: np.flatnonzero(M[i]).tolist() for i in range(704)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g)
    k4 = sum(M[np.ix_(c, c)].sum() // 2 for c in (np.flatnonzero(M[v] & M[w]) for v, w in zip(*np.nonzero(np.triu(M))))) // 6
    t = time.time(); om = ig.Graph.Adjacency(M.tolist(), mode='undirected').clique_number()
    return os.path.basename(path), ok, round(s1 * 10**s2), hashlib.sha256(pynauty.certificate(g)).hexdigest()[:16], int(k4), om, round(time.time() - t)
if __name__ == '__main__':
    random.seed(20261212)
    for s in [random.getrandbits(132) for _ in range(N)]:
        subprocess.run([sys.executable, 'construct.py', '--seed', hex(s), '--out', f'{sp}/g'], cwd=root, check=True, capture_output=True)
    files = [os.path.join(root, f) for f in ('srg704_190_A.g6', 'srg704_190_B.g6')] + sorted(os.path.join(sp, 'g', f) for f in os.listdir(os.path.join(sp, 'g')))
    with Pool(8) as p: res = p.map(analyse, files)
    for r in res: print(*r, flush=True)
    print('files', len(res), 'all srg', all(r[1] for r in res), 'distinct', len({r[3] for r in res}), 'aut', sorted({r[2] for r in res}), 'max clique', max(r[5] for r in res))
