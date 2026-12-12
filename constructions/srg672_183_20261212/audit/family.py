# Random seeds for templates A-D (232-bit sign space each) + the five witnesses: srg check, nauty classes, |Aut|.
import sys, os, random, subprocess, hashlib, numpy as np, networkx as nx, pynauty
from multiprocessing import Pool
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sp = sys.argv[1]; N = int(sys.argv[2])
def analyse(path):
    M = nx.to_numpy_array(nx.from_graph6_bytes(open(path, 'rb').read().strip()), nodelist=range(672), dtype=np.int64)
    I = np.eye(672, dtype=np.int64); ok = np.array_equal(M @ M, 135*I + 6*M + 48)
    g = pynauty.Graph(672, adjacency_dict={i: np.flatnonzero(M[i]).tolist() for i in range(672)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g)
    return os.path.basename(path), ok, round(s1 * 10**s2), hashlib.sha256(pynauty.certificate(g)).hexdigest()[:16]
if __name__ == '__main__':
    random.seed(20261212)
    for t in 'ABCD':
        for _ in range(N):
            s = random.getrandbits(232)
            subprocess.run([sys.executable, 'construct.py', '--template', t, '--seed', hex(s), '--out', f'{sp}/g'], cwd=root, check=True, capture_output=True)
    files = [os.path.join(root, f'srg672_183_{c}.g6') for c in 'ABCDE'] + sorted(os.path.join(sp, 'g', f) for f in os.listdir(os.path.join(sp, 'g')))
    with Pool(8) as p: res = p.map(analyse, files)
    for r in res: print(*r, flush=True)
    print('files', len(res), 'all srg', all(r[1] for r in res), 'distinct', len({r[3] for r in res}), 'aut', sorted({r[2] for r in res}))
