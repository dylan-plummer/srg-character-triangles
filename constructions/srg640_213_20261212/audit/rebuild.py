"""Independent rebuild of srg(640,213,72,70) graph A from the tables printed in construction.tex (transcribed by hand
here; no generator imported), then: srg test, character-basis components, spectrum bookkeeping."""
import numpy as np, networkx as nx, itertools
from scipy.sparse.csgraph import connected_components
dot = lambda u, x: bin(u & x).count('1') & 1
chi = np.array([[1 - 2 * dot(u, x) for x in range(64)] for u in range(64)])
D = [1, 2, 3, 4, 5, 6, 7, 8, 16, 24, 32, 40, 48, 56, 9, 18, 27, 36, 45, 54, 63]
N = 640; A = np.zeros((N, N), dtype=np.int64)
for i in range(10):
    for x in range(64):
        for d in D: A[64 * i + x, 64 * i + (x ^ d)] = 1
def setblock(i, j, EB):
    assert set(np.unique(EB)) <= {0, 8}, (i, j, np.unique(EB))
    A[64 * i:64 * i + 64, 64 * j:64 * j + 64] = EB // 8; A[64 * j:64 * j + 64, 64 * i:64 * i + 64] = (EB // 8).T
def lin(cols, z):
    r = 0
    for k, c in enumerate(cols):
        if (z >> k) & 1: r ^= c
    return r
def Sq(u, a, v, b):
    return np.array([[chi[u, x] * chi[v, y] * (1 - 2 * (dot(a, x) & dot(b, y))) for y in range(64)] for x in range(64)])
H4 = {0: ((50, 43, 3, 7), 59, 'psqr'), 1: ((33, 34, 8, 16), 32, 'pq'), 2: ((12, 20, 1, 2), 4, 'pq'), 3: ((37, 38, 9, 18), 36, 'pq'),
      4: ((33, 11, 1, 6), 49, 'pr'), 5: ((13, 25, 4, 3), 5, 'pr'), 6: ((33, 11, 40, 24), 32, 'pr')}
def bitsz(z): return [(z >> k) & 1 for k in range(4)]
def mono(z):
    p, q, r, s = bitsz(z); return [p & q, p & r, p & s, q & r, q & s, r & s]
def qm(mask, z): return sum(((mask >> k) & 1) * mono(z)[k] for k in range(6)) & 1
def ell4(h, z):
    L, t, m = H4[h]; p, q, r, s = bitsz(z)
    mv = {'psqr': (p & s) ^ (q & r), 'pq': p & q, 'pr': p & r}[m]
    return lin(L, z) ^ (t if mv else 0)
T4 = [((1, 7, 8), (0, 1, 2), 'I'), ((2, 8, 9), (0, 1, 3), 'I'), ((3, 6, 9), (4, 5, 5), 'II'), ((4, 6, 8), (0, 1, 3), 'I'), ((5, 7, 9), (4, 5, 6), 'II')]
MASKS = {'I': (22, 26, 13), 'II': (12, 33, 44)}
for (i, j, k), hs, ty in T4:
    hmap = dict(zip((i, j, k), hs))
    for e_, ((s_, t_), mask) in enumerate(zip(((i, j), (i, k), (j, k)), MASKS[ty])):
        f = lambda z: qm(mask, z) ^ ((((z & 1) ^ ((z >> 1) & 1))) if e_ == 0 else 0)
        W = sum((1 - 2 * f(z)) * np.outer(chi[ell4(hmap[s_], z)], chi[ell4(hmap[t_], z)]) for z in range(16))
        setblock(s_, t_, 4 - W)
T3 = [((0, 1, 4), (3, 12, 21), (56, 12, 26), (56, 12, 26), (7, 7, 1), [(9, 45, 30, 32), (37, 18, 16, 32), (1, 3, 57, 3)]),
      ((0, 3, 5), (1, 29, 47), (18, 41, 38), (24, 37, 51), (7, 5, 3), [(6, 20, 21, 44), (20, 11, 3, 24), (5, 12, 53, 12)]),
      ((0, 6, 7), (5, 11, 39), (27, 44, 17), (27, 44, 61), (7, 5, 3), [(2, 58, 39, 19), (4, 31, 39, 19), (2, 11, 53, 11)]),
      ((1, 2, 5), (54, 10, 31), (32, 21, 26), (18, 15, 38), (7, 1, 7), [(5, 45, 11, 37), (17, 13, 2, 38), (18, 34, 50, 12)]),
      ((2, 3, 4), (8, 34, 52), (24, 14, 43), (54, 10, 31), (7, 7, 1), [(39, 14, 2, 18), (2, 47, 11, 45), (32, 8, 17, 13)])]
def R(rho, z):
    d, e, h = rho & 1, (rho >> 1) & 1, (rho >> 2) & 1; p, q, r = z & 1, (z >> 1) & 1, (z >> 2) & 1
    return (d & q & r) ^ (e & p & r) ^ (h & p & q)
for row, ((i, j, k), Li, Lj, Lk, rhos, args) in enumerate(T3):
    Lm = {i: Li, j: Lj, k: Lk}
    for e_, ((s_, t_), rho, (u, a, v, b)) in enumerate(zip(((i, j), (i, k), (j, k)), rhos, args)):
        f = lambda z: R(rho, z) ^ (((((z >> 1) & 1) ^ ((z >> 2) & 1))) if e_ == 0 else 0)
        W = sum((1 - 2 * f(z)) * np.outer(chi[lin(Lm[s_], z)], chi[lin(Lm[t_], z)]) for z in range(8))
        EB = 4 - W + 2 * Sq(u, a, v, b) - 2 * (1 - 2 * f(rho)) * Sq(u ^ lin(Lm[s_], rho), a, v ^ lin(Lm[t_], rho), b)
        setblock(s_, t_, EB)
PE = [((0, 2), 9, (23, 35, 52), (9, 54, 63), (16, 40, 56)), ((0, 8), 56, (8, 16, 24), (10, 19, 25), (11, 17, 26)),
      ((0, 9), 49, (7, 10, 13), (17, 1, 16), (51, 5, 54)), ((1, 3), 56, (15, 23, 24), (3, 54, 53), (4, 27, 31)),
      ((1, 6), 54, (9, 18, 27), (11, 37, 46), (19, 47, 60)), ((1, 9), 14, (6, 51, 53), (10, 2, 8), (43, 6, 45)),
      ((2, 6), 29, (6, 10, 12), (28, 36, 56), (31, 32, 63)), ((2, 7), 29, (5, 35, 38), (28, 36, 56), (31, 32, 63)),
      ((3, 7), 13, (20, 35, 55), (5, 40, 45), (6, 48, 54)), ((3, 8), 13, (19, 34, 49), (4, 32, 36), (5, 40, 45)),
      ((4, 5), 56, (15, 23, 24), (45, 56, 21), (32, 63, 31)), ((4, 7), 54, (9, 18, 27), (11, 37, 46), (19, 47, 60)),
      ((4, 9), 14, (6, 51, 53), (28, 36, 56), (31, 32, 63)), ((5, 6), 13, (20, 35, 55), (5, 40, 45), (6, 48, 54)),
      ((5, 8), 13, (19, 34, 49), (6, 48, 54), (7, 56, 63))]
for (i, j), a, U, X, Y in PE:
    setblock(i, j, 2 + 2 * sum(Sq(U[t], a, X[t], X[t] ^ Y[t]) for t in range(3)))
S = nx.to_numpy_array(nx.from_graph6_bytes(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'srg640_213_A.g6'), 'rb').read().strip()), nodelist=range(N), dtype=np.int64)
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
print('rebuild == A.g6:', np.array_equal(A, S), ' srg(640,213,72,70):', np.array_equal(A @ A, 143 * I + 2 * A + 70 * J))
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
    if not set(ev) <= {13.0, -11.0}: bad += 1
    sites = len({nc[t] // 64 for t in idx})
    if len(idx) == 3:
        prod = np.sign(C[0, 1] * C[0, 2] * C[1, 2]); key = ('tri', int(prod), C[0, 0])
    else: key = (len(idx), sites, tuple(sorted(np.diag(C))))
    cnt[key] += 1
print('components:', dict(cnt), ' bad:', bad)
ev = Counter(np.round(np.linalg.eigvalsh(A.astype(float)), 6)); print('spectrum', dict(ev))
