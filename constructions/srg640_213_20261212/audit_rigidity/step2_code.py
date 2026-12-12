"""Step 2: binary code ranks and direct checks of (i),(ii)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *

which = sys.argv[1:] or [members()[0]]
deg = np.tile(POP, 10)            # degree of each row/col monomial
site = np.repeat(np.arange(10), 64)

for p in which:
    A = read_g6(p) + SHIFT * np.eye(N, dtype=np.uint8)
    print('==', os.path.basename(p))
    T = T_matrix(A)
    print('T symmetric:', (T == T.T).all())
    hh = T[np.ix_(deg >= 2, deg >= 2)]
    p31 = T[np.ix_(deg == 3, deg == 1)]
    print('high-high nonzero entries:', int(hh.sum()), ' (3,1) nonzero entries:', int(p31.sum()))
    r30, r21, rhl, rhl_all = [], [], [], None
    for k in range(10):
        keep = site != k
        r30.append(gf2_rank(T[np.ix_(keep & (deg == 3), deg == 0)]))
        r21.append(gf2_rank(T[np.ix_(keep & (deg == 2), deg == 1)]))
        rhl.append(gf2_rank(T[np.ix_(keep & (deg >= 2), deg <= 1)]))
    print('rank (3,0) after deleting site k:', r30)
    print('rank (2,1) after deleting site k:', r21)
    print('rank high-row/low-col after deleting site k:', rhl)
    # transpose form used for (ii): low rows (all sites) x high cols outside site k
    rt = [gf2_rank(T[np.ix_(deg <= 1, (site != k) & (deg >= 2))]) for k in range(10)]
    print('rank low-rows x high-cols(outside k):', rt)

    # Direct checks in vertex coordinates
    rows = mat_to_ints(A)
    rC = gf2_rank_rows(rows)
    print('F2 rank of A:', rC, ' kernel dim:', N - rC)
    aff = []
    for i in range(10):
        for b in range(-1, 6):
            v = np.zeros(N, dtype=np.uint8)
            for x in range(64):
                v[64*i + x] = 1 if b < 0 else (x >> b) & 1
            aff.append(v)
    affI = mat_to_ints(np.array(aff))
    print('(i) rank(A + 70 site-affine functions) =', gf2_rank_rows(rows + affI),
          ' rank of affine functions alone =', gf2_rank_rows(affI))
    # (ii) dim(C cap V_k) = dim C + 64 - dim(C + V_k)
    dims = []
    for k in range(10):
        Vk = np.zeros((64, N), dtype=np.uint8)
        for x in range(64):
            Vk[x, 64*k + x] = 1
        dims.append(rC + 64 - gf2_rank_rows(rows + mat_to_ints(Vk)))
    print('(ii) dim of words of C supported on site k:', dims, '(expect 7 each)')
