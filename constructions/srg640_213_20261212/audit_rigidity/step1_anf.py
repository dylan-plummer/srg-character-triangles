"""Step 0+1 (640/213): SRG check, ANF degree <= 3 of A+I blocks, degree-3 part invariant, lower parts vary."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *

paths = members()
print('members:', len(paths))
deg3, low = {}, {}
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
Dg = POP[:, None] + POP[None, :]
for p in paths:
    A = read_g6(p).astype(np.int64)
    ok = (A == A.T).all() and (np.diag(A) == 0).all() and (A @ A == (K - MU) * I + (LAM - MU) * A + MU * J).all()
    M = A + SHIFT * I
    maxdeg = 0; maxdegA = 0
    d3 = np.zeros((N, N), dtype=np.uint8); lo = np.zeros((N, N), dtype=np.uint8)
    for i in range(10):
        for j in range(10):
            C = anf(block(M, i, j))
            nz = Dg[C == 1]
            if nz.size: maxdeg = max(maxdeg, nz.max())
            CA = anf(block(A, i, j)); nzA = Dg[CA == 1]
            if nzA.size: maxdegA = max(maxdegA, nzA.max())
            d3[64*i:64*i+64, 64*j:64*j+64] = C * (Dg == 3)
            lo[64*i:64*i+64, 64*j:64*j+64] = C * (Dg < 3)
    name = os.path.basename(p)[len(PREFIX):len(PREFIX)+12]
    deg3[name] = d3; low[name] = lo
    print(f'{name:14s} SRG({N},{K},{LAM},{MU})={ok} max ANF degree A+I={maxdeg} (A alone: {maxdegA}) '
          f'#deg3={int(d3.sum())} #deg<=2={int(lo.sum())}')
names = list(deg3); ref = names[0]
print('degree-3 part identical to A for all:', all((deg3[n] == deg3[ref]).all() for n in names))
print('members whose deg<=2 part differs from A:', sum(not (low[n] == low[ref]).all() for n in names[1:]), 'of', len(names) - 1)
for n in names[1:4]:
    dd = low[n] ^ low[ref]
    print(f'  A vs {n}: differing coeffs by total degree', {d: int((dd * np.tile(Dg == d, (10, 10))).sum()) for d in range(3)})
A0 = read_g6(paths[0])
print('internal blocks identical across members:',
      all(all((block(read_g6(p), i, i) == block(A0, i, i)).all() for i in range(10)) for p in paths[1:]))
