"""Independent rebuild of srg(576,200,64,72) graph A from the data printed in construction.tex (X, Y, q, rule
W_f(x+y) = -4), no generator imported; srg test; character-basis components; the planes of each frequency."""
import os, numpy as np, networkx as nx
from collections import Counter
from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__))
par = lambda v: bin(v).count('1') & 1
def m(u):
    a, b, c, d = [(u >> k) & 1 for k in range(4)]
    bits = [a, b, c, d, a & b, a & c, a & d, b & c, b & d, c & d]
    return sum(t << k for k, t in enumerate(bits))
ev = lambda h, u: par(h & m(u))
X = [199, 199, 12, 1, 10, 14, 9, 0]; Y = [13, 205, 456, 226, 295, 267, 486, 32]
Qup = {0: [848, 864, 656, 656, 912, 656, 192, 192], 1: [660, 912, 657, 670, 198, 593, 705], 2: [665, 927, 662, 717, 562, 661],
       3: [925, 592, 660, 973, 788], 4: [937, 791, 596, 294], 5: [460, 228, 663], 6: [917, 668], 7: [877]}
q = {}
for i, row in Qup.items():
    for t, val in enumerate(row):
        j = i + 1 + t; q[i, j] = q[j, i] = val
def sub(j, i):
    return ((j % 3 - i % 3) % 3) + 3 * ((j // 3 - i // 3) % 3)
def H(i, j):
    e = sub(j, i); return X[e - 1], Y[e - 1] ^ (192 if i // 3 == 2 else 0)
def h(i, j, u):
    H1, H2 = H(i, j); return ev(H1, u) | (ev(H2, u) << 1)
dot = lambda r, b: par(r & b)
N = 576; A = np.zeros((N, N), dtype=np.int64)
for i in range(9):
    for v in range(64):
        x, r = v & 15, v >> 4
        for w in range(64):
            y, s = w & 15, w >> 4
            if r == s and ((x ^ y) >> 2) & 1: A[64 * i + v, 64 * i + w] = 1
for i in range(9):
    for j in range(i + 1, 9):
        for r in range(4):
            for s in range(4):
                f = [ev(q[i, j], u) ^ dot(r, h(i, j, u)) ^ dot(s, h(j, i, u)) for u in range(16)]
                W = [sum((-1) ** (f[u] ^ par(z & u)) for u in range(16)) for z in range(16)]
                assert set(W) <= {4, -4}
                for x in range(16):
                    for y in range(16):
                        if W[x ^ y] == -4:
                            a, b = 64 * i + 16 * r + x, 64 * j + 16 * s + y; A[a, b] = A[b, a] = 1
S = nx.to_numpy_array(nx.from_graph6_bytes(open(os.path.join(HERE, '..', 'srg576_200_A.g6'), 'rb').read().strip()), nodelist=range(N), dtype=np.int64)
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
print('rebuild == A.g6:', np.array_equal(A, S), ' srg(576,200,64,72):', np.array_equal(A @ A, 200 * I + 64 * A + 72 * (J - I - A)))
Hn = np.array([[(-1) ** par(L & v) for v in range(64)] for L in range(64)]) / 8.0
T = np.kron(np.eye(9), Hn); M = T @ A @ T.T
Q = np.array([[round(M[64 * i, 64 * j]) for j in range(9)] for i in range(9)]); print('quotient eigenvalues', sorted(np.round(np.linalg.eigvalsh(Q)).astype(int)))
nc = [64 * i + L for i in range(9) for L in range(1, 64)]; Mn = M[np.ix_(nc, nc)]
off = np.abs(Mn - np.diag(np.diag(Mn))) > 1e-9
assert set(np.round(np.abs(Mn[off]), 6)) == {8.0}
n, lab = connected_components(off.astype(int), directed=False)
cnt = Counter(); bad = 0; planes = {}
for c in range(n):
    idx = np.flatnonzero(lab == c); C = Mn[np.ix_(idx, idx)]
    if not set(np.round(np.linalg.eigvalsh(C), 6)) <= {8.0, -16.0}: bad += 1
    labels = {nc[t] % 64 for t in idx}; freqs = {L & 15 for L in labels}
    assert len(freqs) == 1
    u = freqs.pop()
    if len(idx) == 3:
        key = ('tri', int(np.sign(C[0, 1] * C[0, 2] * C[1, 2])), C[0, 0], 'u=4' if u == 4 else 'u!=4')
        planes.setdefault(u, set()).add(frozenset(nc[t] // 64 for t in idx))
    else: key = (len(idx), tuple(np.diag(C)), 'u=%d' % u)
    cnt[key] += 1
print('components:', dict(cnt), ' bad:', bad)
lines_ok = all(len(L) == 12 and Counter(s for l in L for s in l) == Counter({s: 4 for s in range(9)}) for L in planes.values())
pairs_ok = all(len({frozenset(p) for l in L for p in __import__('itertools').combinations(sorted(l), 2)}) == 36 for L in planes.values())
print('each frequency: 12 site triples covering every site pair once (an affine plane):', lines_ok and pairs_ok, ' distinct planes:', len({frozenset(L) for L in planes.values()}),
      ' use counts:', sorted(Counter(frozenset(L) for L in planes.values()).values()))
print('spectrum', dict(Counter(np.round(np.linalg.eigvalsh(A.astype(float)), 6))))
