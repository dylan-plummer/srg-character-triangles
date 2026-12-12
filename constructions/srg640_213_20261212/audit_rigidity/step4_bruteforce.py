"""Step 4 sanity: brute-force all 4-subsets of every site; find cross-site 4+4 kernel 8-sets."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from itertools import combinations
from lib import *

p = sys.argv[1] if len(sys.argv) > 1 else members()[0]
A = read_g6(p) + SHIFT * np.eye(N, dtype=np.uint8)
# pack each row into 10 uint64 words
P = np.packbits(A, axis=1, bitorder='little').view(np.uint64)  # (640, 10)
quads = np.array(list(combinations(range(64), 4)), dtype=np.int64)
print(os.path.basename(p), '4-subsets per site:', len(quads))
allv, lab = [], []
for i in range(10):
    R = P[64*i:64*i+64]
    v = R[quads[:, 0]] ^ R[quads[:, 1]] ^ R[quads[:, 2]] ^ R[quads[:, 3]]
    allv.append(v); lab.append(np.full(len(v), i));
V = np.concatenate(allv); L = np.concatenate(lab); Q = np.tile(quads, (10, 1))
order = np.lexsort(V.T[::-1])
Vs = V[order]; Ls = L[order]; Qs = Q[order]
same = np.all(Vs[1:] == Vs[:-1], axis=1)
# group runs of equal vectors
starts = np.where(np.concatenate([[True], ~same]))[0]
ends = np.concatenate([starts[1:], [len(Vs)]])
cross = {}
within = 0
for s, e in zip(starts, ends):
    if e - s < 2:
        continue
    sites = set(Ls[s:e].tolist())
    if len(sites) > 1:
        for a in range(s, e):
            for b in range(a + 1, e):
                if Ls[a] != Ls[b]:
                    key = tuple(sorted((int(Ls[a]), int(Ls[b]))))
                    cross.setdefault(key, []).append((tuple(Qs[a]), tuple(Qs[b])))
    within += e - s
print('cross-site 4+4 zero-sum 8-sets by site pair:', {k: len(v) for k, v in cross.items()})
for k, v in cross.items():
    def isflat(q):
        return q[0] ^ q[1] ^ q[2] ^ q[3] == 0
    print('  pair', k, 'all quads affine planes:', all(isflat(a) and isflat(b) for a, b in v),
          ' example:', v[:2])
print('4-sets lying in some equal-vector class (incl. same site):', within)
