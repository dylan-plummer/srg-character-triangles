# Sample random seeds of the A177 (2^157), B177 (2^168) and extended 182 (2^180) families; srg check + nauty.
import sys, os, random, subprocess, hashlib, numpy as np, networkx as nx, pynauty
from multiprocessing import Pool
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sp = sys.argv[1]; N = int(sys.argv[2])
PY = sys.executable
def analyse(path):
    M = nx.to_numpy_array(nx.from_graph6_bytes(open(path, 'rb').read().strip()), nodelist=range(768), dtype=np.int64)
    k = int(M[0].sum()); I = np.eye(768, dtype=np.int64)
    ok = {177: np.array_equal(M @ M, 135*I - 6*M + 42), 182: np.array_equal(M @ M, 140*I + 4*M + 42)}.get(k, False)
    g = pynauty.Graph(768, adjacency_dict={i: np.flatnonzero(M[i]).tolist() for i in range(768)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g)
    k4 = 0
    for v, w in zip(*np.nonzero(np.triu(M))):
        c = np.flatnonzero(M[v] & M[w]); k4 += M[np.ix_(c, c)].sum() // 2
    return os.path.relpath(path, sp), k, ok, round(s1 * 10**s2), hashlib.sha256(pynauty.certificate(g)).hexdigest()[:16], int(k4 // 6)
if __name__ == '__main__':
    random.seed(20261212)
    for s in [random.getrandbits(157) for _ in range(N)]:
        subprocess.run([PY, 'construct.py', '--template', 'A', '--seed', hex(s), '--out', f'{sp}/gA'], cwd=root, check=True, capture_output=True)
    for s in [random.getrandbits(168) for _ in range(N)]:
        subprocess.run([PY, 'construct.py', '--template', 'B', '--seed', hex(s), '--out', f'{sp}/gB'], cwd=root, check=True, capture_output=True)
    for s in [random.getrandbits(180) for _ in range(N)]:
        subprocess.run([PY, 'extend182.py', '--seed', hex(s), '--out', f'{sp}/g182/ext_{s:x}.g6'], cwd=root, check=True, capture_output=True)
    files = [os.path.join(root, f) for f in ('srg768_177_A.g6', 'srg768_177_B.g6', 'extended182.g6')]
    for d in ('gA', 'gB', 'g182'):
        files += sorted(os.path.join(sp, d, f) for f in os.listdir(os.path.join(sp, d)))
    with Pool(8) as p: res = p.map(analyse, files)
    for r in res: print(*r, flush=True)
    for k in (177, 182):
        rs = [r for r in res if r[1] == k]
        print('degree', k, 'files', len(rs), 'all srg', all(r[2] for r in rs), 'distinct canonical forms', len({r[4] for r in rs}),
              'aut orders', sorted({r[3] for r in rs}))
