"""640/213: degree refinement of merged auxiliary components (worst case and actual {6,7} merge)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
for p in members()[:4]:
    A = read_g6(p).astype(np.int64)
    # vertex degree to each site
    deg = np.stack([A[:, 64*j:64*j+64].sum(1) for j in range(10)], 1)
    const = all((deg[64*i:64*i+64] == deg[64*i]).all() for i in range(10))
    single = [0, 2, 3, 5]
    worst = {}
    for grp in ([1, 4], [6, 7, 8, 9]):
        vecs = {i: tuple(deg[64*i, single]) for i in grp}
        worst[tuple(grp)] = (len(set(vecs.values())) == len(grp), vecs)
    # actual merge observed by brute force: {6,7}; size-64 comps = all other sites
    comps64 = [j for j in range(10) if j not in (6, 7)]
    V = list(range(384, 512))
    classes = {}
    for v in V:
        classes.setdefault(tuple(deg[v, comps64]), []).append(v)
    ok = sorted(map(sorted, classes.values())) == [list(range(384, 448)), list(range(448, 512))]
    print(os.path.basename(p), 'degrees constant per site:', const,
          'worst-case groups separated by degrees to 0,2,3,5:', {k: v[0] for k, v in worst.items()},
          worst[(6, 7, 8, 9)][1], '| actual {6,7} merge split into sites:', ok)
