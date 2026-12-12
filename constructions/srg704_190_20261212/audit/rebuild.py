# Independent rebuild of 704 graph A from the TeX (D and the 10-row table); srg + character components.
import re, numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
tex = open('construction.tex').read()
D = set(map(int, re.findall(r'\d+', tex.split('D=\\{')[1].split('\\}')[0])))
assert len(D) == 30
tab = tex.split('Signed pairs}\\\\')[1].split('\\midrule')[1].split('\\bottomrule')[0]
rows = {}
for line in tab.strip().split('\\\\'):
    if not line.strip(): continue
    c = [x.strip() for x in line.split('&')]
    j, e = int(c[0]), int(c[1])
    rows[j, e] = [tuple(map(int, re.findall(r'-?\d+', x))) for x in c[2:5]]
assert len(rows) == 10
dot = lambda u, x: bin(u & x).count('1') & 1
A = np.zeros((704, 704), np.int64)
for i in range(11):
    for x in range(64):
        for y in range(64):
            if x != y and (x ^ y) in D: A[64*i+x, 64*i+y] = 1
    for j in range(1, 6):
        k = (i + j) % 11
        for x in range(64):
            for y in range(64):
                e = (x >> 5) ^ (y >> 5)
                if all(dot(abs(u), x) ^ dot(v, y) == int(u < 0) for u, v in rows[j, e]):
                    A[64*i+x, 64*k+y] = A[64*k+y, 64*i+x] = 1
S = nx.to_numpy_array(nx.from_graph6_bytes(open('srg704_190_A.g6', 'rb').read().strip()), nodelist=range(704), dtype=np.int64)
I = np.eye(704, dtype=np.int64)
print('rebuild == A.g6', np.array_equal(A, S), 'srg(704,190,54,50)', np.array_equal(A @ A, 140*I + 4*A + 50))
H = np.array([[(-1)**bin(u & x).count('1') for x in range(64)] for u in range(64)]) / 8
T = np.round(np.kron(np.eye(11), H) @ A @ np.kron(np.eye(11), H).T, 9)
for v in (30, -10, 6, -2):
    print(' diag', v, sorted(u for u in range(64) if all(T[64*i+u, 64*i+u] == v for i in range(11))))
quad = sorted(w + 16*(((w>>3)&(w>>2)) ^ ((w>>3)&w) ^ ((w>>1)&w) & 1 if False else 0) for w in [])
idx = [r for r in range(704) if r % 64]
nc, lab = connected_components(np.abs(T[np.ix_(idx, idx)]) > 1e-9, directed=False)
cen = {}; bad = 0
for c in range(nc):
    mem = [idx[k] for k in np.flatnonzero(lab == c)]
    ev = set(np.round(np.linalg.eigvalsh(T[np.ix_(mem, mem)]), 6))
    bad += not ev <= {14.0, -10.0}
    key = (len(mem), tuple(sorted(set(T[m, m] for m in mem)))); cen[key] = cen.get(key, 0) + 1
print(' components', cen, 'bad', bad)
