"""Steps 3+4: 3-spaces with zero row sum, 2-flat (2,1) signatures, site recovery."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from itertools import combinations
from lib import *


def span(vs):
    s = {0}
    for v in vs:
        s |= {x ^ v for x in s}
    return frozenset(s)


def subspaces(dim):
    out = set()
    for vs in combinations(range(1, 64), dim):
        S = span(vs)
        if len(S) == 2 ** dim:
            out.add(S)
    return sorted(out, key=sorted)

H3 = subspaces(3)
H2 = subspaces(2)
print('#3-spaces', len(H3), '#2-spaces', len(H2))

deg = np.tile(POP, 10)

for p in (sys.argv[1:] or [members()[0]]):
    A = read_g6(p).astype(np.int64) + SHIFT * np.eye(N, dtype=np.int64)
    print('==', os.path.basename(p))
    counts, cover_ok, trans_ok = [], [], True
    for i in range(10):
        R = A[64*i:64*i+64]
        good = []
        for H in H3:
            idx = sorted(H)
            if (R[idx].sum(0) % 2 == 0).all():
                good.append(H)
                # all 8 translates also zero?
                for a in range(64):
                    if not (R[[a ^ h for h in idx]].sum(0) % 2 == 0).all():
                        trans_ok = False
        counts.append(len(good))
        cov = set().union(*good) if good else set()
        cover_ok.append(cov == set(range(64)))
    print('3-space counts:', counts)
    print('union covers all of F2^6 per site:', cover_ok, ' all translates zero:', trans_ok)

    # step 4: (2,1) signature of each 2-space in each site
    T = T_matrix(A.astype(np.uint8)).astype(np.int64)
    lincols = np.where(deg == 1)[0]          # 60 linear target monomials
    sigs = []
    nd = []
    zc = []
    for i in range(10):
        R = A[64*i:64*i+64]
        S = {}
        for H in H2:
            idx = sorted(H)
            rs = R[idx].sum(0) % 2                    # row sum (640 vector)
            # monomial coordinates of the row-sum word: apply column Mobius transform per site
            w = np.concatenate([(MOB @ rs[64*j:64*j+64]) % 2 for j in range(10)])
            key = tuple(w[lincols])
            # translation invariance of the linear-in-target part
            for a in (5, 17, 42):
                rs2 = R[[a ^ h for h in idx]].sum(0) % 2
                w2 = np.concatenate([(MOB @ rs2[64*j:64*j+64]) % 2 for j in range(10)])
                assert tuple(w2[lincols]) == key
            S.setdefault(key, []).append(H)
        sigs.append(set(S))
        zc.append(len(S.get(tuple([0]*60), [])))
        nd.append(len(S))
    print('distinct 60-bit signatures per site:', nd)
    for i in range(10):
        for j in range(i + 1, 10):
            inter = sigs[i] & sigs[j]
            if inter:
                print(f'  sites {i},{j} share {len(inter)} signature(s); zero? {[sum(k)==0 for k in inter]}')
    print('  number of 2-spaces with zero signature per site:', zc)
