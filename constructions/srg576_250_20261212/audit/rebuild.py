"""Independent rebuild of 576/250 graph A from formulas (1) and (2) of construction.tex (own code, data typed from the
note), srg check, and the character-basis component census (triangles, squares, isolated)."""
import numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
D = {5,7,10,12,18,19,21,22,24,26,27,28,29,30,34,38,44,45,46,47,50,54,56,58,60,62}
dot = lambda a, x: bin(a & x).count('1') & 1
chi = lambda a, x: -1 if dot(a, x) else 1
Sq = lambda u, a, v, b, x, y: chi(u, x) * chi(v, y) * (-1 if (dot(a, x) and dot(b, y)) else 1)
dirs1 = {(1, 0): (0, 19, 22, 34, 14, 37, 33, 7), (0, 1): (0, 24, 42, 7, 3, 7, 59, 6), (1, 1): (18, 7, 54, 11, 8, 33, 63, 37)}
dir4 = [(10, 1, 51, 5), (32, 5, 57, 5), (16, 4, 12, 1), (58, 4, 6, 4)]
def ell(o, r, s, t, z):
    p, q, w = z; v = o
    if p: v ^= r
    if q: v ^= s
    if w: v ^= t
    return v
Z = [(p, q, w) for p in (0, 1) for q in (0, 1) for w in (0, 1)]
T = lambda z: (z[1], z[0] ^ z[1], z[2])
def block1(dat):
    o, r, s, t, u, a, v, b = dat
    B = np.zeros((64, 64), int)
    for x in range(64):
        for y in range(64):
            tot = 4 - sum((-1 if (z[1] & z[2]) else 1) * chi(ell(o, r, s, t, z), x) * chi(ell(o, r, s, t, T(z)), y) for z in Z)
            tot += 2 * Sq(u, a, v, b, x, y) - 2 * Sq(u ^ r, a, v ^ s, b, x, y)
            assert tot % 8 == 0 and tot // 8 in (0, 1), (dat, x, y, tot)
            B[x, y] = tot // 8
    return B
def block2():
    B = np.zeros((64, 64), int)
    for x in range(64):
        for y in range(64):
            tot = 4 + 2 * sum((-1 if j == 0 else 1) * Sq(u, a, v, b, x, y) for j, (u, a, v, b) in enumerate(dir4))
            assert tot % 8 == 0 and tot // 8 in (0, 1); B[x, y] = tot // 8
    return B
blocks = {h: block1(d) for h, d in dirs1.items()}; blocks[(1, 2)] = block2()
site = lambda i, j: (i % 3) + 3 * (j % 3)
A = np.zeros((576, 576), int)
for i in range(3):
    for j in range(3):
        s0 = site(i, j)
        for x in range(64):
            for y in range(64):
                if x != y and (x ^ y) in D: A[64*s0+x, 64*s0+y] = 1
        for h, B in blocks.items():
            s1 = site(i + h[0], j + h[1])
            A[64*s0:64*s0+64, 64*s1:64*s1+64] = B
            A[64*s1:64*s1+64, 64*s0:64*s0+64] = B.T
S = nx.to_numpy_array(nx.from_graph6_bytes(open('srg576_250_A.g6', 'rb').read().strip()), nodelist=range(576), dtype=int)
I = np.eye(576, dtype=int)
print('rebuild == A.g6:', np.array_equal(A, S), ' srg(576,250,106,110):', np.array_equal(A @ A, 140 * I - 4 * A + 110))
H = np.array([[chi(u, x) for x in range(64)] for u in range(64)]) / 8
Wm = np.kron(np.eye(9), H); Tm = np.round(Wm @ A @ Wm.T, 6)
idx = [r for r in range(576) if r % 64]
off = np.abs(Tm[np.ix_(idx, idx)]) > 1e-9; np.fill_diagonal(off, False)
nc, lab = connected_components(off, directed=False)
cen = {}; bad = 0
for c in range(nc):
    mem = [idx[k] for k in np.flatnonzero(lab == c)]
    ev = set(np.round(np.linalg.eigvalsh(Tm[np.ix_(mem, mem)]), 6)); bad += not ev <= {10.0, -14.0}
    key = (len(mem), len({x // 64 for x in mem}), tuple(sorted(Tm[x, x] for x in mem)))
    cen[key] = cen.get(key, 0) + 1
print('components (size, #sites, diagonals): count =', cen, ' bad =', bad)
