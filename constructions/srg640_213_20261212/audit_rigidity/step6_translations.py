"""Step 6: translation equations rank; empirical translations; nauty canonical forms."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, random
from lib import *


paths = members()
A = read_g6(paths[0])


def supports(A):
    A = A.astype(np.int64)
    E = {}
    for i in range(10):
        for j in range(i + 1, 10):
            Wt = WAL @ block(A, i, j) @ WAL.T
            E[i, j] = {(u, v): int(Wt[u, v]) // 512 for u in range(64) for v in range(64)
                       if Wt[u, v] != 0 and (u, v) != (0, 0)}
    return E

E = supports(A)
# character graph components
adj = {}
for (i, j), d in E.items():
    for (u, v) in d:
        adj.setdefault((i, u), set()).add((j, v)); adj.setdefault((j, v), set()).add((i, u))
seen, comps = set(), []
for n in adj:
    if n in seen: continue
    st, c = [n], set()
    while st:
        x = st.pop()
        if x in c: continue
        c.add(x); st.extend(adj[x] - c)
    seen |= c; comps.append(c)
from collections import Counter
print('character components by size:', Counter(len(c) for c in comps),
      ' labels covered:', len(seen), '(expect 630)')
tri_nodes = set().union(*[c for c in comps if len(c) == 3])


def row(i, u, j, v):
    r = 0
    for b in range(6):
        if (u >> b) & 1: r |= 1 << (6 * i + b)
        if (v >> b) & 1: r |= 1 << (6 * j + b)
    return r

rows_all = [row(i, u, j, v) for (i, j), d in E.items() for (u, v) in d]
rows_tri = [row(i, u, j, v) for (i, j), d in E.items() for (u, v) in d if (i, u) in tri_nodes and (j, v) in tri_nodes]
print('translation equation rank, all support positions:', gf2_rank_rows(rows_all), 'of', len(rows_all),
      '; triangle edges only:', gf2_rank_rows(rows_tri), 'of', len(rows_tri))
# rank per site: 6 each, i.e. no nonzero t fixes all signs
# --- empirical translations
rng = random.Random(7)
def translate(A, t):
    perm = np.array([64 * i + (x ^ t[i]) for i in range(10) for x in range(64)])
    return A[np.ix_(perm, perm)]           # B'(x,y) = B(x+t_i, y+t_j)
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
for trial in range(5):
    t = [rng.randrange(64) for _ in range(10)]
    At = translate(A, t)
    Ai = At.astype(np.int64)
    srg = (Ai @ Ai == (K - MU) * I + (LAM - MU) * Ai + MU * J).all()
    Et = supports(At)
    same_supp = all(set(Et[k]) == set(E[k]) for k in E)
    same_int = all((block(At, i, i) == block(A, i, i)).all() for i in range(10))
    pred = all(Et[(i, j)][(u, v)] == E[(i, j)][(u, v)] * (-1) ** (dot(u, t[i]) ^ dot(v, t[j]))
               for (i, j), d in E.items() for (u, v) in d)
    nd = sum(Et[k][uv] != E[k][uv] for k in E for uv in E[k])
    print(f't={t}: SRG={srg} same internal={same_int} same support={same_supp} '
          f'sign rule holds={pred} #sign changes={nd} equal to A={(At == A).all()}')

