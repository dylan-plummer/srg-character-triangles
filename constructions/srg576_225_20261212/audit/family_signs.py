"""576/225 family: (1) coupling-sign vectors of the members for seed 0 and the 204 unit seeds -> affine dimension;
(2) site translations (9 sites x 6 bits): closure in the family's affine span and the rank rho of their action;
(3) 20 random seeds + the seeds 1 and 2^171-1: srg check, nauty canonical forms and |Aut|."""
import sys, random, hashlib, numpy as np, pynauty, importlib.util
spec = importlib.util.spec_from_file_location('c576b', 'construct.py'); c576b = importlib.util.module_from_spec(spec); spec.loader.exec_module(c576b)
H = np.array([[(-1) ** bin(u & x).count('1') for x in range(64)] for u in range(64)]) / 8
W = np.kron(np.eye(9), H)
def adj(seed):
    rows = c576b.construct(seed)
    A = np.zeros((576, 576), np.int64)
    for i, r in enumerate(rows):
        A[i] = [(r >> j) & 1 for j in range(576)]
    return A
A0 = adj(0); T0 = np.round(W @ A0 @ W.T, 6)
supp = [(a, b) for a in range(576) for b in range(a + 1, 576) if a // 64 != b // 64 and a % 64 and b % 64 and abs(T0[a, b]) > 1e-9]
def signs(A):
    T = np.round(W @ A @ W.T, 6)
    assert all(abs(abs(T[a, b]) - 8) < 1e-6 for a, b in supp)
    return sum((1 << t) for t, (a, b) in enumerate(supp) if T[a, b] < 0)
def rank2(vecs):
    piv = {}; r = 0
    for v in vecs:
        while v:
            hb = v.bit_length() - 1
            if hb in piv: v ^= piv[hb]
            else: piv[hb] = v; r += 1; break
    return r
s0 = signs(A0)
diffs = [signs(adj(1 << i)) ^ s0 for i in range(171)]
dimF = rank2(diffs); print('couplings', len(supp), ' affine dimension of the family (unit seeds):', dimF, flush=True)
tr = []
for site in range(9):
    for b in range(6):
        v = 0
        for t, (a, c) in enumerate(supp):
            ua, uc = a % 64, c % 64
            if (a // 64 == site and (ua >> b) & 1) ^ (c // 64 == site and (uc >> b) & 1): v |= 1 << t
        tr.append(v)
rho = rank2(tr); closed = rank2(diffs + tr) == dimF
print('translation action rank rho:', rho, ' translations stay in the family:', closed, ' => translation classes 2^%d' % (dimF - rho), flush=True)
random.seed(576225); I = np.eye(576, dtype=np.int64); certs = set(); auts = []
for seed in [0, 1, (1 << 171) - 1] + [random.randrange(12 ** 3 << 171) for _ in range(20)]:
    A = adj(seed); assert np.array_equal(A @ A, 135 * I - 6 * A + 90)
    g = pynauty.Graph(576, adjacency_dict={i: np.flatnonzero(A[i]).tolist() for i in range(576)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g); auts.append(round(s1 * 10 ** s2))
    certs.add(hashlib.sha256(pynauty.certificate(g)).hexdigest())
print('23 members: all srg; distinct canonical forms:', len(certs), ' |Aut| values:', sorted(set(auts)), flush=True)
