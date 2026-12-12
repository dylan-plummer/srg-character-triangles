"""Count all sign assignments on the fixed character support of graph A that give an SRG.

Usage: count_signings.py FAMILY   (FAMILY = 210 or 213)
Own code. Support recovered from the Walsh transform of graph A.
Conditions: (a) every cross block has 0/1 entries; (b) on every character component
(C - rI)(C - sI) = 0, where C = diag(internal eigenvalues) + 8*signed adjacency.
Necessity: (A - rI)(A - sI) = mu J kills nonconstant characters and A preserves each
component span. Sufficiency is tested by building random counted members and checking A^2.
"""
import sys, os, random, itertools
from collections import Counter
import numpy as np

FAM = sys.argv[1]
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
if FAM == '210':
    G6 = f'{ROOT}/srg640_210_20261212/srg640_210_A.g6'
    D = {1, 2, 3, 4, 8, 12, 16, 32, 48, 21, 42, 63, 27, 45, 54, 30, 39, 57}
    K, LAM, MU, R, S = 210, 66, 70, 10, -14
    CLAIM = 2 ** 209
else:
    G6 = f'{ROOT}/srg640_213_20261212/srg640_213_A.g6'
    D = {1, 2, 3, 4, 5, 6, 7, 8, 16, 24, 32, 40, 48, 56, 9, 18, 27, 36, 45, 54, 63}
    K, LAM, MU, R, S = 213, 72, 70, 13, -11
    CLAIM = 9 * 2 ** 207
N = 640


def read_g6(path):
    s = open(path, 'rb').read().strip()
    d = [c - 63 for c in s]
    n = (d[1] << 12) | (d[2] << 6) | d[3]; d = d[4:]
    bits = [(x >> k) & 1 for x in d for k in range(5, -1, -1)]
    A = np.zeros((n, n), dtype=np.int64); idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]: A[i, j] = A[j, i] = 1
            idx += 1
    return A

par = lambda z: bin(z).count('1') & 1
WAL = np.array([[(-1) ** par(u & x) for x in range(64)] for u in range(64)], dtype=np.int64)
A = read_g6(G6)
blk = lambda M, i, j: M[64*i:64*i+64, 64*j:64*j+64]

# ---- support from Walsh transform
E, cst = {}, {}
for i in range(10):
    for j in range(i + 1, 10):
        Wt = WAL @ blk(A, i, j) @ WAL.T
        assert set(np.unique(Wt).tolist()) <= {0, 512, -512, 1024, 1536}
        cst[i, j] = int(Wt[0, 0]) // 512
        E[i, j] = sorted((u, v) for u in range(64) for v in range(64) if Wt[u, v] and (u, v) != (0, 0))
        assert all(u and v for u, v in E[i, j])
signA = {}
for (i, j), L in E.items():
    Wt = WAL @ blk(A, i, j) @ WAL.T
    for (u, v) in L: signA[i, j, u, v] = int(Wt[u, v]) // 512
lam = {u: int(sum((-1) ** par(u & d) for d in D)) for u in range(64)}
# internal blocks are Cayley(D)
for i in range(10):
    Bi = blk(A, i, i)
    assert all(Bi[x, y] == ((x ^ y) in D) for x in range(64) for y in range(64))
print('positions:', sum(map(len, E.values())), ' block sizes:', Counter(map(len, E.values())),
      ' constants:', Counter(cst.values()))

# ---- character components
edges = [(i, j, u, v) for (i, j), L in E.items() for (u, v) in L]
adj = {}
for e in edges:
    i, j, u, v = e
    adj.setdefault((i, u), []).append(e); adj.setdefault((j, v), []).append(e)
seen, comps = set(), []
for n0 in adj:
    if n0 in seen: continue
    nodes, es, st = set(), set(), [n0]
    while st:
        x = st.pop()
        if x in nodes: continue
        nodes.add(x)
        for e in adj[x]:
            es.add(e); st += [(e[0], e[2]), (e[1], e[3])]
    seen |= nodes; comps.append((sorted(nodes), sorted(es)))
print('components (nodes,edges):', Counter((len(n), len(e)) for n, e in comps), ' nodes covered:', len(seen))


def allowed(nodes, es):
    """Sign patterns (tuple of +-1 over es) with (C-rI)(C-sI)=0."""
    ix = {n: k for k, n in enumerate(nodes)}
    out = []
    for sg in itertools.product((1, -1), repeat=len(es)):
        C = np.diag([lam[u] for (_, u) in nodes]).astype(np.int64)
        for s_, (i, j, u, v) in zip(sg, es):
            C[ix[i, u], ix[j, v]] = C[ix[j, v], ix[i, u]] = 8 * s_
        I = np.eye(len(nodes), dtype=np.int64)
        if not ((C - R * I) @ (C - S * I)).any(): out.append(sg)
    return out

local, linking = {}, []      # local[block] = list of (edge positions, allowed patterns)
comp_types = Counter()
for nodes, es in comps:
    al = allowed(nodes, es)
    bl = {(e[0], e[1]) for e in es}
    prods = Counter(int(np.prod(a)) for a in al)
    comp_types[(len(nodes), len(es), len(bl), tuple(sorted(lam[u] for _, u in nodes)), len(al), tuple(sorted(prods.items())))] += 1
    if len(bl) == 1:
        local.setdefault(bl.pop(), []).append((es, set(al)))
    else:
        # verify allowed set is a parity condition: all patterns with a fixed product
        p = set(prods); assert len(p) == 1 and len(al) == 2 ** (len(es) - 1)
        linking.append((es, p.pop()))
for t, c in sorted(comp_types.items()): print('  component type (nodes,edges,#blocks,diag,#allowed,products):', t, 'x', c)

# ---- per-block enumeration: binary entries + local component conditions
CH = {}
for (i, j), L in E.items():
    CH[i, j] = np.array([np.outer(WAL[u], WAL[v]).ravel() for (u, v) in L], dtype=np.int32)
valid = {}
for (i, j), L in E.items():
    m = len(L); X = CH[i, j]; good = []
    for start in range(0, 2 ** m, 4096):
        idx = np.arange(start, min(2 ** m, start + 4096))
        Sg = 1 - 2 * ((idx[:, None] >> np.arange(m)) & 1).astype(np.int32)
        val = cst[i, j] + Sg @ X
        ok = ((val == 0) | (val == 8)).all(1)
        good += idx[ok].tolist()
    pos = {e: k for k, e in enumerate(L)}
    nb = len(good)
    for es, al in local.get((i, j), []):
        ks = [pos[(e[2], e[3])] for e in es]
        good = [g for g in good if tuple(1 - 2 * ((g >> k) & 1) for k in ks) in al]
    valid[i, j] = (good, nb)

# ---- link blocks
bl_adj = {b: set() for b in E}
for es, _ in linking:
    bs = {(e[0], e[1]) for e in es}
    for b in bs: bl_adj[b] |= bs - {b}
groups, done = [], set()
for b in E:
    if b in done: continue
    g, st = set(), [b]
    while st:
        x = st.pop()
        if x in g: continue
        g.add(x); st += list(bl_adj[x])
    done |= g; groups.append(sorted(g))
print('block groups by size:', Counter(map(len, groups)))


def wht(h):
    h = list(h); n = len(h); s = 1
    while s < n:
        for a in range(0, n, 2 * s):
            for b in range(a, a + s):
                x, y = h[b], h[b + s]; h[b], h[b + s] = x + y, x - y
        s *= 2
    return h

total = 1
summary = Counter()
for g in groups:
    if len(g) == 1:
        b = g[0]; cnt = len(valid[b][0])
        summary[('single', len(E[b]), valid[b][1], cnt)] += 1
        total *= cnt; continue
    assert len(g) == 3
    tris = [(es, p) for es, p in linking if {(e[0], e[1]) for e in es} <= set(g)]
    assert all(len({(e[0], e[1]) for e in es}) == 3 and len(es) == 3 for es, _ in tris)
    T = len(tris)
    target = sum((1 << t) for t, (_, p) in enumerate(tris) if p == -1)   # odd number of minus signs
    Hs = []
    for b in g:
        pos = {(u, v): k for k, (u, v) in enumerate(E[b])}
        ks = []
        for es, _ in tris:
            e = [e for e in es if (e[0], e[1]) == b][0]
            ks.append(pos[(e[2], e[3])])
        h = [0] * (1 << T)
        for s_ in valid[b][0]:
            pat = sum(((s_ >> k) & 1) << t for t, k in enumerate(ks))
            h[pat] += 1
        Hs.append(wht(h))
    cnt = sum(Hs[0][w] * Hs[1][w] * Hs[2][w] * (-1) ** par(w & target) for w in range(1 << T))
    assert cnt % (1 << T) == 0
    cnt //= 1 << T
    summary[('triple', T, tuple(len(valid[b][0]) for b in g), tuple(valid[b][1] for b in g), cnt)] += 1
    total *= cnt
for k, v in sorted(summary.items(), key=str): print('  ', k, 'x', v)
e2 = 0; t2 = total
while t2 % 2 == 0: t2 //= 2; e2 += 1
print(f'TOTAL signings = {t2} * 2^{e2};  claimed = {CLAIM == total and "MATCH" or "MISMATCH"}')

# ---- membership of A, translations, and random counted members are SRGs
def sign_ok(sg):
    for (i, j), L in E.items():
        code = sum(1 << k for k, (u, v) in enumerate(L) if sg[i, j, u, v] == -1)
        if code not in set(valid[i, j][0]): return False
    return all(np.prod([sg[e] for e in es]) == p for es, p in linking)
vset = {b: set(v[0]) for b, v in valid.items()}
def sign_ok(sg):
    for (i, j), L in E.items():
        if sum(1 << k for k, (u, v) in enumerate(L) if sg[i, j, u, v] == -1) not in vset[i, j]: return False
    return all(np.prod([sg[e] for e in es]) == p for es, p in linking)
print('graph A sign vector counted:', sign_ok(signA))
rng = random.Random(1)
def translate(sg, t):
    return {(i, j, u, v): s_ * (-1) ** (par(u & t[i]) ^ par(v & t[j])) for (i, j, u, v), s_ in sg.items()}
def build(sg):
    M = A.copy()
    for (i, j), L in E.items():
        val = cst[i, j] + sum(sg[i, j, u, v] * np.outer(WAL[u], WAL[v]) for (u, v) in L)
        assert ((val == 0) | (val == 8)).all()
        M[64*i:64*i+64, 64*j:64*j+64] = val // 8; M[64*j:64*j+64, 64*i:64*i+64] = (val // 8).T
    return M
def is_srg(M):
    I = np.eye(N, dtype=np.int64)
    return bool((M @ M == (K - MU) * I + (LAM - MU) * M + MU * np.ones((N, N), dtype=np.int64)).all())
assert (build(signA) == A).all()
def sample():
    sg = {}
    for g in groups:
        if len(g) == 1:
            b = g[0]; pick = {b: rng.choice(valid[b][0])}
        else:
            tris = [(es, p) for es, p in linking if {(e[0], e[1]) for e in es} <= set(g)]
            b3 = g[2]
            pos3 = {(u, v): k for k, (u, v) in enumerate(E[b3])}
            while True:
                pick = {b: rng.choice(valid[b][0]) for b in g[:2]}
                cand = {(b[0], b[1], u, v): 1 - 2 * ((pick[b] >> k) & 1) for b in g[:2] for k, (u, v) in enumerate(E[b])}
                need = {}
                for es, p in tris:
                    e3 = [e for e in es if (e[0], e[1]) == b3][0]
                    other = np.prod([cand[e] for e in es if e != e3])
                    need[pos3[(e3[2], e3[3])]] = p * other
                opts = [c for c in valid[b3][0] if all(1 - 2 * ((c >> k) & 1) == v for k, v in need.items())]
                if opts: pick[b3] = rng.choice(opts); break
        sg.update({(b[0], b[1], u, v): 1 - 2 * ((pick[b] >> k) & 1) for b in g for k, (u, v) in enumerate(E[b])})
    return sg
res = []
for _ in range(4):
    sg = sample(); M = build(sg)
    t = [rng.randrange(64) for _ in range(10)]
    st = translate(sg, t)
    res.append((sign_ok(sg), is_srg(M), sign_ok(st), is_srg(build(st))))
print('random counted members (counted, SRG, translate counted, translate SRG):', res)
# a counted-looking but invalid signing should fail: flip one triangle sign of A
e0 = linking[0][0][0]; bad = dict(signA); bad[e0] *= -1
print('flipping one triangle-edge sign of A: counted =', sign_ok(bad))
