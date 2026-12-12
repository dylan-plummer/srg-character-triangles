"""Independent rebuild of srg(640,210,66,70) graph A from the tables printed in construction.tex (transcribed by hand
here; no generator imported), then: srg test, character-basis components, spectrum bookkeeping."""
import numpy as np, networkx as nx, itertools
from scipy.sparse.csgraph import connected_components
dot = lambda u, x: bin(u & x).count('1') & 1
chi = np.array([[1 - 2 * dot(u, x) for x in range(64)] for u in range(64)])
D = [1, 2, 3, 4, 8, 12, 16, 32, 48, 21, 42, 63, 27, 45, 54, 30, 39, 57]
N = 640; A = np.zeros((N, N), dtype=np.int64)
for i in range(10):
    for x in range(64):
        for d in D: A[64 * i + x, 64 * i + (x ^ d)] = 1
def setblock(i, j, EB):  # EB = 8B as 64x64 (x at i, y at j)
    assert set(np.unique(EB)) <= {0, 8}, (i, j, np.unique(EB))
    A[64 * i:64 * i + 64, 64 * j:64 * j + 64] = EB // 8; A[64 * j:64 * j + 64, 64 * i:64 * i + 64] = (EB // 8).T
def lin(cols, z):   # z bits low first
    r = 0
    for k, c in enumerate(cols):
        if (z >> k) & 1: r ^= c
    return r
def Sq(u, a, v, b):
    return np.array([[chi[u, x] * chi[v, y] * (1 - 2 * (dot(a, x) & dot(b, y))) for y in range(64)] for x in range(64)])
# four-bit triples
H4 = {0: ((1, 2, 8, 16), 30, 'psqr'), 1: ((27, 24, 18, 20), 26, 'psqr'), 2: ((1, 11, 5, 16), 43, 'pq'), 3: ((2, 7, 10, 32), 23, 'pq')}
def mono(z):
    p, q, r, s = [(z >> k) & 1 for k in range(4)]
    return [p & q, p & r, p & s, q & r, q & s, r & s]
def qm(mask, z): return sum(((mask >> k) & 1) * mono(z)[k] for k in range(6)) & 1
def ell4(h, z):
    L, t, m = H4[h]; p, q, r, s = [(z >> k) & 1 for k in range(4)]
    mv = ((p & s) ^ (q & r)) if m == 'psqr' else (p & q)
    return lin(L, z) ^ (t if mv else 0)
T4 = [((0, 6, 7), (0, 2, 2)), ((1, 7, 8), (0, 3, 2)), ((2, 8, 9), (1, 3, 2)), ((3, 6, 9), (1, 3, 3))]
comps_expected = []
for (i, j, k), hs in T4:
    hmap = dict(zip((i, j, k), hs))
    for (s_, t_), mask in zip(((i, j), (i, k), (j, k)), (26, 22, 12)):
        W = sum((1 - 2 * qm(mask, z)) * np.outer(chi[ell4(hmap[s_], z)], chi[ell4(hmap[t_], z)]) for z in range(16))
        setblock(s_, t_, 4 - W)
# three-bit triples
T3 = [((0, 1, 4), (53, 23, 51), (31, 62, 50), (38, 31, 11), (7, 2, 6), [(41, 20, 5, 11), (32, 25, 41, 2), (35, 4, 29, 35)]),
      ((0, 3, 5), (31, 62, 50), (38, 31, 56), (25, 41, 56), (7, 6, 2), [(5, 11, 55, 10), (35, 4, 31, 36), (36, 21, 53, 8)]),
      ((1, 2, 5), (53, 23, 51), (37, 43, 15), (26, 38, 16), (2, 7, 6), [(32, 25, 26, 7), (41, 20, 18, 35), (25, 6, 15, 20)]),
      ((2, 3, 4), (19, 33, 48), (40, 2, 34), (40, 16, 24), (7, 6, 1), [(44, 20, 41, 2), (38, 9, 19, 55), (23, 13, 13, 24)]),
      ((4, 6, 8), (7, 2, 4), (19, 35, 63), (15, 35, 48), (7, 6, 1), [(22, 44, 3, 53), (10, 43, 41, 7), (41, 7, 3, 53)]),
      ((5, 7, 9), (6, 1, 4), (28, 35, 44), (28, 35, 48), (7, 6, 1), [(21, 61, 26, 5), (32, 18, 26, 5), (37, 10, 51, 10)])]
def R(rho, z):
    d, e, h = rho & 1, (rho >> 1) & 1, (rho >> 2) & 1; p, q, r = z & 1, (z >> 1) & 1, (z >> 2) & 1
    return (d & q & r) ^ (e & p & r) ^ (h & p & q)
for row, ((i, j, k), Li, Lj, Lk, rhos, args) in enumerate(T3):
    Lm = {i: Li, j: Lj, k: Lk}
    for e_, ((s_, t_), rho, (u, a, v, b)) in enumerate(zip(((i, j), (i, k), (j, k)), rhos, args)):
        f = lambda z: R(rho, z) ^ (((z & 1) ^ ((z >> 1) & 1)) if (row < 3 and e_ == 0) else 0)
        W = sum((1 - 2 * f(z)) * np.outer(chi[lin(Lm[s_], z)], chi[lin(Lm[t_], z)]) for z in range(8))
        EB = 4 - W + 2 * Sq(u, a, v, b) - 2 * (1 - 2 * f(rho)) * Sq(u ^ lin(Lm[s_], rho), a, v ^ lin(Lm[t_], rho), b)
        setblock(s_, t_, EB)
PE = [((0, 2), 1, (10, 48, 58), (22, 41, 63), (23, 53, 34)), ((0, 8), 2, (28, 40, 52), (26, 47, 53), (29, 38, 59)),
      ((0, 9), 3, (25, 37, 60), (3, 54, 53), (6, 60, 58)), ((1, 3), 3, (25, 37, 60), (17, 52, 37), (28, 51, 47)),
      ((1, 6), 1, (10, 48, 58), (25, 31, 6), (55, 62, 9)), ((1, 9), 2, (28, 40, 52), (22, 43, 61), (25, 46, 55)),
      ((2, 6), 20, (10, 39, 45), (26, 47, 53), (29, 38, 59)), ((2, 7), 20, (8, 32, 40), (22, 43, 61), (25, 46, 55)),
      ((3, 7), 35, (15, 22, 25), (53, 3, 54), (58, 6, 60)), ((3, 8), 35, (14, 19, 29), (25, 31, 6), (55, 62, 9)),
      ((5, 4), 44, (11, 19, 24), (25, 46, 55), (26, 47, 53)), ((4, 7), 45, (15, 17, 30), (23, 41, 62), (29, 38, 59)),
      ((4, 9), 45, (14, 18, 28), (23, 41, 62), (29, 38, 59)), ((5, 6), 1, (12, 34, 46), (22, 37, 51), (23, 43, 60)),
      ((5, 8), 45, (9, 23, 30), (22, 51, 37), (23, 60, 43))]
for (i, j), a, U, X, Y in PE:
    setblock(i, j, 2 + 2 * sum(Sq(U[t], a, X[t], X[t] ^ Y[t]) for t in range(3)))
S = nx.to_numpy_array(nx.from_graph6_bytes(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'srg640_210_A.g6'), 'rb').read().strip()), nodelist=range(N), dtype=np.int64)
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
print('rebuild == A.g6:', np.array_equal(A, S), ' srg(640,210,66,70):', np.array_equal(A @ A, 140 * I - 4 * A + 70 * J))
# character basis
Hn = chi / 8.0; Tm = np.kron(np.eye(10), Hn)
M = Tm @ A @ Tm.T
deg = {(i, j): int(round(M[64 * i, 64 * j])) for i in range(10) for j in range(10)}
Q = np.array([[deg[i, j] for j in range(10)] for i in range(10)]); print('quotient eigenvalues', sorted(np.round(np.linalg.eigvalsh(Q)).astype(int)))
nc = [64 * i + u for i in range(10) for u in range(1, 64)]
Mn = M[np.ix_(nc, nc)]
off = np.abs(Mn - np.diag(np.diag(Mn))) > 1e-9
assert set(np.round(np.abs(Mn[off]), 6)) == {8.0}
n, lab = connected_components(off.astype(int), directed=False)
from collections import Counter
cnt = Counter(); bad = 0
for c in range(n):
    idx = np.flatnonzero(lab == c); C = Mn[np.ix_(idx, idx)]
    ev = np.round(np.linalg.eigvalsh(C), 6)
    if not set(ev) <= {10.0, -14.0}: bad += 1
    sites = len({nc[t] // 64 for t in idx})
    if len(idx) == 3:
        prod = np.sign(C[0, 1] * C[0, 2] * C[1, 2]); key = ('tri', int(prod), C[0, 0])
    else: key = (len(idx), sites, tuple(sorted(np.diag(C))))
    cnt[key] += 1
print('components:', dict(cnt), ' bad:', bad)
ev = Counter(np.round(np.linalg.eigvalsh(A.astype(float)), 6)); print('spectrum', dict(ev))
