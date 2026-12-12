"""576/200 family: (1) coupling-sign vectors for index 0 and the 69 unit indices -> affine dimension;
(2) site translations (9 sites x 6 bits) and the simultaneous x-translations: closure and rank rho;
(3) 20 random indices + 1, 2^69-1: srg check, nauty canonical forms and |Aut|. construct.py is used only to
generate members."""
import os, sys, io, contextlib, random, hashlib, numpy as np, pynauty, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('c200', os.path.join(HERE, '..', 'construct.py')); c200 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(c200); DIRS = c200.family()
def adj(index):
    rows = c200.build(c200.coefficients(index, DIRS)); return np.array([list(r) for r in rows], dtype=np.int64)
par = lambda v: bin(v).count('1') & 1
H = np.array([[(-1) ** par(u & x) for x in range(64)] for u in range(64)]) / 8; W = np.kron(np.eye(9), H)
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
diffs = [signs(adj(1 << i)) ^ s0 for i in range(69)]
dimF = rank2(diffs); print('couplings', len(supp), ' affine dimension of the family (unit indices):', dimF, flush=True)
tr = []
for site in range(9):
    for b in range(6):
        v = 0
        for t, (a, c) in enumerate(supp):
            ua, uc = a % 64, c % 64
            if (a // 64 == site and (ua >> b) & 1) ^ (c // 64 == site and (uc >> b) & 1): v |= 1 << t
        tr.append(v)
rho = rank2(tr); closed = rank2(diffs + tr) == dimF
glob = [0] * 4
for b in range(4):
    v = 0
    for t, (a, c) in enumerate(supp):
        if ((a % 64) >> b & 1) ^ ((c % 64) >> b & 1): v |= 1 << t
    glob[b] = v
print('translation action rank rho:', rho, ' translations stay in the family:', closed, ' simultaneous x-translations act trivially:', all(v == 0 for v in glob),
      ' => translation classes 2^%d' % (dimF - rho), flush=True)
random.seed(576200); I = np.eye(576, dtype=np.int64); J = np.ones((576, 576), dtype=np.int64); certs = set(); auts = []
idx = [0, 1, 2 ** 69 - 1] + [random.getrandbits(69) for _ in range(20)]
for k in idx:
    A = adj(k); assert np.array_equal(A @ A, 200 * I + 64 * A + 72 * (J - I - A))
    g = pynauty.Graph(576, adjacency_dict={i: np.flatnonzero(A[i]).tolist() for i in range(576)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g); auts.append(round(s1 * 10 ** s2))
    certs.add(hashlib.sha256(pynauty.certificate(g)).hexdigest())
print(len(idx), 'members: all srg; distinct canonical forms:', len(certs), ' |Aut| values:', sorted(set(auts)), flush=True)
