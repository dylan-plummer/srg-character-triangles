"""Independent recomputation of Table 2 (dimensions of the sign/lift solution spaces).
Everything is read off the witness graphs themselves (character-basis matrix T), not from the authors' tables:
 top-bit families (m=6): an entry is a pair of couplings (i,ubar+fh) - (j, vbar+(f+d)h), f=0,1, i<j, ubar low; its bits are
   q (sign at f=0), d (lift shift) and e (ratio of the two signs). Rows = entries of a site pair with the same e.
   Skeleton triangles = the entry triples of the character triangles (one skeleton triangle per two lifted ones).
   Homogeneous system (Section 4): per row sum dq = sum dd = 0; per skeleton triangle i<j<k: sum dd = 0, and
   dd = 0 on all three entries with sum dq = 0 if the label is of mixed type, else sum dq + e_jk dd_ij = 0.
 672 (m=5, no lifts): one variable per coupling; per site pair and per triangle the number of changes is even.
GF(2) ranks by elimination on Python integers. Also checks that the witness's own bits satisfy the conditions."""
import sys, numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
W = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'constructions') + '/'
def load(path):
    G = nx.from_graph6_bytes(open(path, 'rb').read().strip()); return nx.to_numpy_array(G, nodelist=range(G.number_of_nodes()))
def charmat(A, m):
    N = 2 ** m; H = np.array([[(-1) ** bin(u & x).count('1') for x in range(N)] for u in range(N)]) / np.sqrt(N)
    Wm = np.kron(np.eye(len(A) // N), H); return np.round(Wm @ A @ Wm.T, 6)
def rank2(rows, nv):
    piv = {}; r = 0
    for v in rows:
        while v:
            hb = v.bit_length() - 1
            if hb in piv: v ^= piv[hb]
            else: piv[hb] = v; r += 1; break
    return r
def triangles(T, N, nsites):
    idx = [r for r in range(len(T)) if r % N]
    sub = np.abs(T[np.ix_(idx, idx)]) > 1e-9
    np.fill_diagonal(sub, False)
    nc, lab = connected_components(sub, directed=False)
    comps = [[idx[k] for k in np.flatnonzero(lab == c)] for c in range(nc)]
    return [c for c in comps if len(c) == 3]
def topbit(path, fixed_pair=lambda i, j: False):
    m, N, h, w = 6, 64, 32, 8
    A = load(path); T = charmat(A, m); n = len(A) // N
    ent = {}                                    # key (i,j,ubar,vbar) -> (q,d,e)
    for i in range(n):
        for j in range(i + 1, n):
            if fixed_pair(i, j): continue
            B = T[N*i:N*i+N, N*j:N*j+N]
            for u in range(1, h):
                for v in range(1, N):
                    if abs(B[u, v]) < 1e-9: continue
                    assert abs(abs(B[u, v]) - w) < 1e-6
                    s1 = B[u ^ h, v ^ h]; assert abs(abs(s1) - w) < 1e-6
                    ent[(i, j, u, v & 31)] = (int(B[u, v] < 0), v >> 5, int(np.sign(s1) != np.sign(B[u, v])))
    keys = sorted(ent); col = {k: t for t, k in enumerate(keys)}; E = len(keys)
    rows = {}
    for k in keys: rows.setdefault((k[0], k[1], ent[k][2]), []).append(k)
    assert all(len(v) == 3 for v in rows.values()), 'row sizes'
    skel = {}
    for tri in triangles(T, N, n):
        sites = sorted(x // N for x in tri)
        if len(set(sites)) < 3: continue
        byS = {x // N: x % N for x in tri}
        i, j, k = sites
        kk = [(i, j, byS[i] & 31, byS[j] & 31), (i, k, byS[i] & 31, byS[k] & 31), (j, k, byS[j] & 31, byS[k] & 31)]
        if not all(x in col for x in kk): continue
        mixed = T[N*i + (byS[i] & 31), N*i + (byS[i] & 31)] != T[N*i + (byS[i] | h), N*i + (byS[i] | h)]
        skel[tuple(kk)] = mixed
    Q = lambda k: 1 << col[k]; Dd = lambda k: 1 << (E + col[k])
    eqs = []
    for r in rows.values():
        eqs.append(sum(Q(k) for k in r)); eqs.append(sum(Dd(k) for k in r))
    for (eij, eik, ejk), mixed in skel.items():
        eqs.append(Dd(eij) ^ Dd(eik) ^ Dd(ejk))
        if mixed:
            eqs += [Dd(eij), Dd(eik), Dd(ejk)]; eqs.append(Q(eij) ^ Q(eik) ^ Q(ejk))
        else:
            eqs.append(Q(eij) ^ Q(eik) ^ Q(ejk) ^ (Dd(eij) if ent[ejk][2] else 0))
    # base point check: the witness's own (q,d) satisfy the inhomogeneous versions on rows and closure
    ok_rows = all(sum(ent[k][0] for k in r) % 2 == 0 and sum(ent[k][1] for k in r) % 2 == 0 for r in rows.values())
    ok_close = all((ent[a][1] + ent[b][1] + ent[c][1]) % 2 == 0 for (a, b, c) in skel)
    rk = rank2(eqs, 2 * E); rkd = rank2(eqs + [Dd(k) for k in keys], 2 * E)
    print(f'{path.split("/")[-1]}: entries {E}, rows {len(rows)}, skeleton triangles {len(skel)} ({sum(skel.values())} mixed), '
          f'equations {len(eqs)}, rank {rk}, dim {2*E - rk}, dim with d fixed {2*E - rkd}; witness rows/closure ok: {ok_rows}/{ok_close}', flush=True)
def plain672(path):
    m, N, w = 5, 32, 8
    A = load(path); T = charmat(A, m); n = len(A) // N
    coup = {}
    for i in range(n):
        for j in range(i + 1, n):
            B = T[N*i:N*i+N, N*j:N*j+N]
            for u in range(1, N):
                for v in range(1, N):
                    if abs(B[u, v]) > 1e-9: assert abs(abs(B[u, v]) - w) < 1e-6; coup[(i, j, u, v)] = len(coup)
    eqs = {}
    for (i, j, u, v), t in coup.items(): eqs[(i, j)] = eqs.get((i, j), 0) | (1 << t)
    tris = triangles(T, N, n); teq = []
    for tri in tris:
        byS = sorted((x // N, x % N) for x in tri)
        (i, a), (j, b), (k, c) = byS
        teq.append((1 << coup[(i, j, a, b)]) | (1 << coup[(i, k, a, c)]) | (1 << coup[(j, k, b, c)]))
    rk = rank2(list(eqs.values()) + teq, len(coup))
    print(f'{path.split("/")[-1]}: couplings {len(coup)}, site pairs {len(eqs)}, triangles {len(tris)}, rank {rk}, dim {len(coup) - rk}', flush=True)
which = sys.argv[1]
if which == '182': topbit(W + 'srg768_182_20261212/srg768_182_A.g6', fixed_pair=lambda i, j: i // 3 == j // 3)
if which == '177': topbit(W + 'srg768_177_20261212/srg768_177_A.g6'); topbit(W + 'srg768_177_20261212/srg768_177_B.g6')
if which == '704': topbit(W + 'srg704_190_20261212/srg704_190_A.g6')
if which == '672':
    for c in 'ABCD': plain672(W + f'srg672_183_20261212/srg672_183_{c}.g6')
