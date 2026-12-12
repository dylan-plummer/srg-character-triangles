# Check the character-level proof directly on the matrix of graph A.
import numpy as np, sys
A = np.load(sys.argv[1]).astype(float)
H = np.array([[(-1)**bin(u & x).count('1') for x in range(64)] for u in range(64)]) / 8
W = np.kron(np.eye(12), H); T = W @ A @ W.T
T = np.round(T, 9)
S = {1,2,3,17,18,19}; D = {4,8,12}
Hs = {5,10,15,32,37,42,47}; Om = set(range(32)) - {0,5,10,15,16}
def pred(u):
    if u == 16: return 14
    if u == 48: return -10
    if u in {s+32 for s in S} | D | {d+32 for d in D}: return 6
    return -2
ok = all(T[64*i+u, 64*i+u] == pred(u) for i in range(12) for u in range(1, 64))
print('within-site eigenvalues as claimed:', ok)
# formula check
def formula(u):
    p, r, g, h = u & 3, (u >> 2) & 3, (u >> 4) & 1, (u >> 5) & 1
    return 4*(p==0) + 4*(r==0) - 2 + 4*(-1)**g*(p==0) + 4*(-1)**h*(r==0)*(4*(p==0)-1)
print('character-sum formula matches:', all(formula(u) == T[u, u] for u in range(1, 64)))
# off-diagonal structure on nonconstant characters
nz = {}
bad = 0
for i in range(12):
    for u in range(1, 64):
        r = 64*i + u
        nb = [c for c in np.flatnonzero(T[r]) if c != r and c % 64 != 0]
        nz[r] = nb
        if any(abs(T[r, c]) != 8 for c in nb): bad += 1
print('off-diagonal entries all +-8:', bad == 0)
iso = [u for u in range(1,64) if all(not nz[64*i+u] for i in range(12))]
print('isolated labels:', iso)
print('H labels couple only within group, to same label:', all(
    all(c % 64 == u and c//64//3 == i//3 for c in nz[64*i+u]) and len(nz[64*i+u]) == 2 for i in range(12) for u in Hs))
tri_ok = True; counts = {}
for i in range(12):
    for u in range(1, 64):
        if u in Hs or u in (16, 48): continue
        nb = nz[64*i+u]
        if len(nb) != 2 or T[nb[0], nb[1]] == 0: tri_ok = False; continue
        tri = [64*i+u] + nb; d = {T[x, x] for x in tri}
        sgn = np.sign(T[tri[0], tri[1]] * T[tri[1], tri[2]] * T[tri[0], tri[2]])
        key = (tuple(d), sgn); counts[key] = counts.get(key, 0) + 1
        if len(d) != 1 or (d == {6}) != (sgn < 0): tri_ok = False
print('every other character lies in a triangle with constant diagonal, sign product - iff diagonal 6:', tri_ok)
print('triangle census (diag, sign product): count/3 =', {k: v//3 for k, v in counts.items()})
# quotient
Q = np.array([[A[64*i:64*i+64, 64*j:64*j+64].sum()/64 for j in range(12)] for i in range(12)])
print('quotient eigenvalues', sorted(np.round(np.linalg.eigvalsh(Q), 6)))
