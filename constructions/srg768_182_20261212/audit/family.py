# Sample random seeds of the 2^120 family; verify srg; nauty canonical forms + |Aut|; K4-per-edge minima.
import sys, os, random, subprocess, hashlib, numpy as np, networkx as nx, pynauty
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(here); out = sys.argv[1]
def load(path):
    G = nx.from_graph6_bytes(open(path, 'rb').read().strip()); return nx.to_numpy_array(G, nodelist=range(768), dtype=np.int64)
def analyse(path):
    M = load(path); I = np.eye(768, dtype=np.int64)
    ok = np.array_equal(M @ M, 140*I + 4*M + 42) and (M == M.T).all() and not M.trace()
    g = pynauty.Graph(768, adjacency_dict={i: np.flatnonzero(M[i]).tolist() for i in range(768)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g)
    cert = hashlib.sha256(pynauty.certificate(g)).hexdigest()[:16]
    k4 = [];
    for v, w in zip(*np.nonzero(np.triu(M))):
        c = np.flatnonzero(M[v] & M[w]); k4.append(M[np.ix_(c, c)].sum() // 2)
    k4 = np.array(k4)
    return os.path.basename(path), ok, round(s1 * 10**s2), norb, cert, int(k4.min()), int((k4 == k4.min()).sum()), int(k4.sum() // 6)
if __name__ == '__main__':
    random.seed(20261212); seeds = [random.getrandbits(120) for _ in range(int(sys.argv[2]))]
    for s in seeds:
        subprocess.run([sys.executable, '-I', os.path.join(root, 'construct.py'), '--seed', hex(s), '--out', out], check=True, capture_output=True)
    files = [os.path.join(root, f'srg768_182_{c}.g6') for c in 'ABC'] + sorted(os.path.join(out, f) for f in os.listdir(out) if f.endswith('.g6'))
    with Pool(8) as p:
        res = p.map(analyse, files)
    for r in res: print(*r, flush=True)
    print('files', len(res), 'all srg', all(r[1] for r in res), 'distinct canonical forms', len({r[4] for r in res}))
