"""Step 0+1: SRG check, ANF degree <= 3, degree-3 part invariant, lower parts vary."""
import numpy as np, os
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *

paths = members()
print('members:', len(paths))
deg3 = {}
low = {}
for p in paths:
    A = read_g6(p).astype(np.int64)
    I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
    ok = (A == A.T).all() and (np.diag(A) == 0).all() and (A @ A == 140 * I - 4 * A + 70 * J).all()
    maxdeg = 0
    d3 = np.zeros((N, N), dtype=np.uint8); lo = np.zeros((N, N), dtype=np.uint8)
    for i in range(10):
        for j in range(10):
            C = anf(block(A, i, j))
            D = POP[:, None] + POP[None, :]
            nz = D[C == 1]
            if nz.size:
                maxdeg = max(maxdeg, nz.max())
            d3[64*i:64*i+64, 64*j:64*j+64] = C * (D == 3)
            lo[64*i:64*i+64, 64*j:64*j+64] = C * (D < 3)
    name = os.path.basename(p)[10:22]
    deg3[name] = d3; low[name] = lo
    print(f'{name:14s} SRG(640,210,66,70)={ok} max ANF degree={maxdeg} '
          f'#deg3 coeffs={int(d3.sum())} #deg<=2 coeffs={int(lo.sum())}')

names = list(deg3)
ref = names[0]
print('degree-3 part identical to A for all:', all((deg3[n] == deg3[ref]).all() for n in names))
diff_low = [n for n in names[1:] if not (low[n] == low[ref]).all()]
print('members whose deg<=2 part differs from A:', len(diff_low), 'of', len(names) - 1)
# per-degree breakdown of differences A vs B
for n in names[1:4]:
    dd = (low[n] ^ low[ref])
    cnt = {}
    for i in range(10):
        for j in range(10):
            C = dd[64*i:64*i+64, 64*j:64*j+64]
            D = POP[:, None] + POP[None, :]
            for d in range(3):
                cnt[d] = cnt.get(d, 0) + int((C * (D == d)).sum())
    print(f'  A vs {n}: differing coeffs by total degree {cnt}')
# internal blocks: identical across members?
print('internal blocks identical across members:',
      all(all((read_g6(p)[64*i:64*i+64, 64*i:64*i+64] == read_g6(paths[0])[64*i:64*i+64, 64*i:64*i+64]).all()
              for i in range(10)) for p in paths[1:4]))
