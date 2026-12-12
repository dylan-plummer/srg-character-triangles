"""Step 5: D-preserving linear maps, site permutations from S_5, label-map matching on supports."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from itertools import permutations, product
from lib import *

SITES = ['01', '12', '23', '03', '02', '13', '04', '14', '24', '34']
D = {1, 2, 3, 4, 8, 12, 16, 32, 48, 21, 42, 63, 27, 45, 54, 30, 39, 57}


def supports(A):
    A = A.astype(np.int64)
    E = {}
    for i in range(10):
        for j in range(10):
            if i == j:
                continue
            Wt = WAL @ block(A, i, j) @ WAL.T
            vals = set(np.unique(Wt).tolist())
            assert vals <= {0, 512, -512, 512 * 2, 512 * 3}, vals
            E[i, j] = {(u, v): int(Wt[u, v]) // 512 for u in range(64) for v in range(64)
                       if Wt[u, v] != 0 and (u, v) != (0, 0)}
            assert all(abs(s) == 1 for s in E[i, j].values())
            assert all(u and v for (u, v) in E[i, j]), (i, j)
    return E

paths = members()
A = read_g6(paths[0])
# internal graph sanity: block ii is Cayley(F2^6, D)
for i in range(10):
    Bi = block(A, i, i)
    assert all(Bi[x, y] == ((x ^ y) in D) for x in range(64) for y in range(64))
print('internal blocks = Cay(F2^6, D): True')
# quotient check
Qd = np.array([[block(A, i, j).sum(1)[0] for j in range(10)] for i in range(10)])
inter = lambda i, j: len(set(SITES[i]) & set(SITES[j])) > 0
assert all((Qd[i, j] == (18 if i == j else 24 if inter(i, j) else 16)) for i in range(10) for j in range(10))
print('quotient degrees 18/24/16 confirmed')

E = supports(A)
supp = {k: frozenset(v) for k, v in E.items()}
sizes = {k: len(v) for k, v in supp.items()}
print('support sizes |E_ij| (i<j):', {f'{i}{j}': sizes[i, j] for i in range(10) for j in range(i+1, 10)})
# same support for all members, signs differ
for p in paths[1:]:
    E2 = supports(read_g6(p))
    assert all(frozenset(E2[k]) == supp[k] for k in supp), p
nsign_diff = sum(E2[k][uv] != E[k][uv] for k in supp for uv in supp[k])
print(f'all {len(paths)} members have identical Walsh supports; last member differs from A in {nsign_diff} signed positions')
# E_ji is transpose of E_ij
assert all(supp[j, i] == frozenset((v, u) for u, v in supp[i, j]) for i, j in supp)

# --- linear maps preserving D: backtracking on images of basis vectors
def apply(cols, x):
    y = 0
    for b in range(6):
        if (x >> b) & 1:
            y ^= cols[b]
    return y

G = []
def bt(cols):
    k = len(cols)
    if k == 6:
        G.append(tuple(cols)); return
    span_img = {apply(cols, x) for x in range(1 << k)}
    for c in range(1, 64):
        if c in span_img:
            continue
        nc = cols + [c]
        ok = True
        for x in range(1 << k, 1 << (k + 1)):       # new vectors in the span
            if ((x in D) != (apply(nc, x) in D)):
                ok = False; break
        if ok:
            bt(nc)
bt([])
print('|linear maps preserving D| =', len(G))
# independent cross-check: brute check each found map maps D onto D and is invertible
assert all({apply(g, d) for d in D} == D and len({apply(g, x) for x in range(64)}) == 64 for g in G)
# closure under composition (group)
Gs = set(G)
comp = lambda g, h: tuple(apply(g, apply(h, 1 << b)) for b in range(6))
assert all(comp(g, h) in Gs for g in G[:50] for h in G)
print('closed under composition (spot check 50x2160): True')

# action on character labels: chi_u(g^{-1}x) = chi_{g^{-T}u}(x)
def transpose(g):
    # matrix M[r][c] = bit r of g[c]; transpose cols t[c'] has bit r'=bit c' of g[r']
    return tuple(sum(((g[r] >> c) & 1) << r for r in range(6)) for c in range(6))
def inverse(g):
    inv = [None] * 6
    for x in range(64):
        y = apply(g, x)
        if y in (1, 2, 4, 8, 16, 32):
            inv[y.bit_length() - 1] = x
    return tuple(inv)
LAB = [transpose(inverse(g)) for g in G]       # inverse transposes
print('set of inverse transposes == set of transposes:', set(LAB) == {transpose(g) for g in G})

# --- site permutations from letter permutations
def site_perm(sigma):
    idx = {frozenset(s): k for k, s in enumerate(SITES)}
    return tuple(idx[frozenset(str(sigma[int(c)]) for c in SITES[k])] for k in range(10))
pis = sorted({site_perm(s) for s in permutations(range(5))})
print('# site permutations from S5:', len(pis))
pis_size = [pi for pi in pis if all(sizes[i, j] == sizes[pi[i], pi[j]] for (i, j) in sizes)]
print('# preserving |E_ij| sizes:', len(pis_size))
Uproj = {k: frozenset(u for u, v in s) for k, s in supp.items()}
pis_size_U = [pi for pi in pis if all(len(Uproj[i, j]) == len(Uproj[pi[i], pi[j]]) for (i, j) in sizes)]
print('# preserving |U_ij| sizes:', len(pis_size_U))

def img(h, S):
    return frozenset(apply(h, u) for u in S)

survivors = []
for pi in pis:
    opts = []
    for i in range(10):
        oi = [h for h in LAB if all(img(h, Uproj[i, j]) == Uproj[pi[i], pi[j]] for j in range(10) if j != i)]
        opts.append(oi)
    nopt = [len(o) for o in opts]
    if all(nopt):
        print('pi', pi, 'local options after U matching:', nopt)
        # full E matching on all ordered pairs
        full = 0
        good_tuples = []
        for choice in product(*opts):
            if all(frozenset((apply(choice[i], u), apply(choice[j], v)) for u, v in supp[i, j]) == supp[pi[i], pi[j]]
                   for i in range(10) for j in range(10) if i != j):
                good_tuples.append(choice)
        print('   full E-consistent tuples:', len(good_tuples))
        survivors.append((pi, good_tuples, opts))
ident = tuple(range(10)); idg = (1, 2, 4, 8, 16, 32)
print('identity pi among survivors with U:', any(s[0] == ident for s in survivors))
for pi, gt, opts in survivors:
    print('  pi', pi, 'E-consistent:', len(gt), ' all identity labels:', all(all(h == idg for h in t) for t in gt))
    if pi == ident:
        for i in (7, 9):
            for h in opts[i]:
                if h == idg: continue
                bad = [j for j in range(10) if j != i and
                       frozenset((apply(h, u), v) for u, v in supp[i, j]) != supp[i, j]]
                print(f'   site {i} nonidentity option fails (g_i,1)E_ij=E_ij for j in', bad)
