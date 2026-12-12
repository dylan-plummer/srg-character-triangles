# Independent rebuild of graph A from the page-1 rule of construction.tex (does not import construct.py).
import re, sys, numpy as np, networkx as nx
tex = open(sys.argv[1]).read()
rows = re.findall(r'^\$(\d+)\$ & \$(\d+)\$ & (.*?)\\\\', tex, re.M)
assert len(rows) == 18, len(rows)
rho = {0:1,1:2,2:0,3:7,7:11,11:3,4:8,8:9,9:4,5:6,6:10,10:5}
pairs = {}
for i, j, rest in rows:
    sp = re.findall(r'\((-?\d+),(-?\d+)\)', rest); assert len(sp) == 6
    halves = [[(abs(int(a)), int(b), int(a.startswith('-'))) for a, b in sp[3*e:3*e+3]] for e in (0, 1)]
    i, j = int(i), int(j)
    for _ in range(3):
        key = (min(i, j), max(i, j))
        assert key not in pairs
        pairs[key] = halves if i < j else [[(v, u, q) for u, v, q in h] for h in halves]
        i, j = rho[i], rho[j]
grp = lambda s: s // 3
assert len(pairs) == 54 and all(grp(i) != grp(j) for i, j in pairs)
dot = lambda u, x: bin(u & x).count('1') & 1
A = np.zeros((768, 768), np.int64)
for i in range(12):
    for j in range(i, 12):
        for x in range(64):
            for y in range(64):
                if i == j and x == y: continue
                z = x ^ y; a, b, c, d = z & 3, (z >> 2) & 3, (z >> 4) & 1, (z >> 5) & 1
                if i == j:
                    J = {(0,0): a == 0 or b == 0, (1,0): b == 0, (0,1): a != 0, (1,1): False}[(c, d)]
                elif grp(i) == grp(j):
                    J = a == b and d == 0
                else:
                    J = all(dot(u, x) ^ dot(v, y) == q for u, v, q in pairs[(i, j)][d])
                if J: A[64*i+x, 64*j+y] = A[64*j+y, 64*i+x] = 1
G = nx.from_graph6_bytes(open(sys.argv[2], 'rb').read().strip())
B = nx.to_numpy_array(G, nodelist=range(768), dtype=np.int64)
print('rebuild == supplied A.g6:', np.array_equal(A, B))
for name in sys.argv[2:]:
    G = nx.from_graph6_bytes(open(name, 'rb').read().strip()); M = nx.to_numpy_array(G, nodelist=range(768), dtype=np.int64)
    I = np.eye(768, dtype=np.int64); Jm = np.ones_like(M)
    ok = (M == M.T).all() and not M.diagonal().any() and np.array_equal(M @ M, 182*I + 46*M + 42*(Jm - I - M))
    ev = np.round(np.linalg.eigvalsh(M.astype(float))).astype(int)
    print(name, 'A^2 identity', ok, 'spectrum', dict(zip(*np.unique(ev, return_counts=True))))
np.save('A_rebuilt.npy', A)   # input for audit/characters.py
