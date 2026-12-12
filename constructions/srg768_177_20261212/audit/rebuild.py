# Independent rebuild of 177 A (from the TeX table) and B (from B.txt) using the page-1/page-2 rule; srg + character checks.
import re, sys, numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
tex = open('construction.tex').read()
body = tex.split('\\midrule')[1].split('\\bottomrule')[0]
rowsA = []
for line in body.strip().split('\\\\'):
    cells = [c.strip().strip('$') for c in line.split('&')]
    if len(cells) < 12: continue
    for half in (cells[:6], cells[6:]):
        i, j, e = map(int, half[:3])
        prs = [tuple(map(int, re.findall(r'-?\d+', c))) for c in half[3:]]
        rowsA.append((i, j, e, prs))
assert len(rowsA) == 40, len(rowsA)
rho = lambda i: i // 3 * 3 + (i + 1) % 3
def expandA():
    out = []
    for i, j, e, prs in rowsA:
        for _ in range(3):
            out.append((i, j, e, prs)); i, j = rho(i), rho(j)
    return out
rowsB = []
for line in open('B.txt'):
    z = list(map(int, line.split())); rowsB.append((z[0], z[1], z[2], [(z[3], z[4]), (z[5], z[6]), (z[7], z[8])]))
dot = lambda u, x: bin(u & x).count('1') & 1
t = lambda x: x >> 5
def internal(z):
    a, b, c, h = z & 3, (z >> 2) & 3, (z >> 4) & 1, z >> 5
    return ((c, h) == (0, 0) and a and b) or ((c, h) == (0, 1) and a == 0) or ((c, h) == (1, 1) and b == 0)
def build(rows):
    A = np.zeros((768, 768), np.int64)
    for i in range(12):
        for x in range(64):
            for y in range(64):
                if x != y and internal(x ^ y): A[64*i+x, 64*i+y] = 1
    seen = {}
    for i, j, e, prs in rows:
        assert i != j
        seen[(min(i, j), max(i, j), e)] = seen.get((min(i, j), max(i, j), e), 0) + 1
        for x in range(64):
            for y in range(64):
                if t(x) ^ t(y) != e: continue
                if all(dot(abs(u), x) ^ dot(v, y) == int(u < 0) for u, v in prs):
                    A[64*i+x, 64*j+y] = A[64*j+y, 64*i+x] = 1
    assert max(seen.values()) == 1
    return A
I = np.eye(768, dtype=np.int64)
H = np.array([[(-1)**bin(u & x).count('1') for x in range(64)] for u in range(64)]) / 8
W = np.kron(np.eye(12), H)
for name, rows, g6 in (('A', expandA(), 'srg768_177_A.g6'), ('B', rowsB, 'srg768_177_B.g6')):
    A = build(rows)
    S = nx.to_numpy_array(nx.from_graph6_bytes(open(g6, 'rb').read().strip()), nodelist=range(768), dtype=np.int64)
    print(name, 'rows', len(rows), 'rebuild == supplied', np.array_equal(A, S),
          'srg(768,177,36,42)', np.array_equal(A @ A, 135*I - 6*A + 42), )
    T = np.round(W @ A @ W.T, 9)
    diag = {u: set(T[64*i+u, 64*i+u] for i in range(12)) for u in range(64)}
    print('  within-site values:', {v: sorted(u for u in range(1, 64) if diag[u] == {v}) for v in (9, -7, 1)} )
    nz = (np.abs(T) > 1e-9); idx = [r for r in range(768) if r % 64]
    sub = nz[np.ix_(idx, idx)]
    nc, lab = connected_components(sub, directed=False)
    sizes = np.bincount(lab); bad = 0; census = {}
    for c in range(nc):
        mem = [idx[k] for k in np.flatnonzero(lab == c)]
        ev = np.round(np.linalg.eigvalsh(T[np.ix_(mem, mem)]), 6)
        if not set(ev) <= {9.0, -15.0}: bad += 1
        key = (len(mem), tuple(sorted(set(T[m, m] for m in mem))))
        census[key] = census.get(key, 0) + 1
    print('  character components:', census, 'components with eigenvalue outside {9,-15}:', bad)
    np.save(f'A177{name}_rebuilt.npy', A)
