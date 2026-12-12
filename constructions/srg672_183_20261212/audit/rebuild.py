# Independent rebuild of 672 graph A from construction.tex; srg check; character components.
import re, numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
tex = open('construction.tex').read()
tab = tex.split('first pair & second pair & third pair\\\\')[1].split('\\midrule')[1].split('\\bottomrule')[0]
rows = {}
for line in tab.strip().split('\\\\'):
    if not line.strip(): continue
    c = [x.strip() for x in line.split('&')]
    rows[int(c[0])] = [tuple(map(int, re.findall(r'-?\d+', x))) for x in c[1:4]]
assert len(rows) == 9
def mul(i, j):
    a, b = i % 7, i // 7; c, e = j % 7, j // 7
    return (a + pow(2, b) * c) % 7 + 7 * ((b + e) % 3)
inv = {i: next(j for j in range(21) if mul(i, j) == 0) for i in range(21)}
D = set(rows); allD = D | {inv[d] for d in D}
assert len(allD) == 18 and not (allD & {0, 7, 14}), sorted(allD)
dot = lambda u, x: bin(u & x).count('1') & 1
grp = lambda i: i % 7
A = np.zeros((672, 672), np.int64)
for i in range(21):
    for j in range(21):
        if i == j:
            for x in range(32):
                for y in range(32):
                    z = x ^ y
                    if z and dot(7, z) == 0 and dot(11, z) == 0: A[32*i+x, 32*i+y] = 1
        elif grp(i) == grp(j):
            for x in range(32):
                for y in range(32):
                    z = x ^ y
                    fails = (dot(4, z) != 0) + (dot(12, z) != 1) + (dot(20, z) != 0) + (dot(28, z) != 0)
                    if fails == 1: A[32*i+x, 32*j+y] = 1
        else:
            d = mul(inv[i], j)
            if d not in D: continue          # oriented the other way; filled when (j, i) is processed
            for x in range(32):
                for y in range(32):
                    if all(dot(abs(u), x) ^ dot(v, y) == int(u < 0) for u, v in rows[d]):
                        A[32*i+x, 32*j+y] = A[32*j+y, 32*i+x] = 1
assert (A == A.T).all()
S = nx.to_numpy_array(nx.from_graph6_bytes(open('srg672_183_A.g6', 'rb').read().strip()), nodelist=range(672), dtype=np.int64)
I = np.eye(672, dtype=np.int64)
print('rebuild == A.g6', np.array_equal(A, S), 'srg(672,183,54,48)', np.array_equal(A @ A, 135*I + 6*A + 48))
H = np.array([[(-1) ** bin(u & x).count('1') for x in range(32)] for u in range(32)]) / np.sqrt(32)
W = np.kron(np.eye(21), H); T = np.round(W @ A @ W.T, 9)
print(' local values', {v: [u for u in range(1, 32) if T[u, u] == v] for v in sorted(set(T[u, u] for u in range(1, 32)))})
idx = [r for r in range(672) if r % 32]
nc, lab = connected_components(np.abs(T[np.ix_(idx, idx)]) > 1e-9, directed=False)
cen = {}; bad = 0
for c in range(nc):
    mem = [idx[k] for k in np.flatnonzero(lab == c)]
    ev = set(np.round(np.linalg.eigvalsh(T[np.ix_(mem, mem)]), 6)); bad += not ev <= {15.0, -9.0}
    key = (len(mem), tuple(sorted(set(T[m, m] for m in mem)))); cen[key] = cen.get(key, 0) + 1
print(' components', cen, 'bad', bad, ' off-diagonal magnitudes', sorted(set(np.abs(T[np.ix_(idx, idx)][np.abs(T[np.ix_(idx, idx)]) > 1e-9]).round(6))))
