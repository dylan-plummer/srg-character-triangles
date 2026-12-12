"""A4 labeling of the twelve sites of the (768,182,46,42) construction.
A4 = V4 x| C3 with V4 = {e,x,y,xy}, c x c^-1 = y, c y c^-1 = xy. Site 3a+t  <->  v_a c^t, (v_0..v_3) = (e,x,y,xy), t=0,1,2.
Checks: (1) groups {3a,3a+1,3a+2} are the left cosets vC of C = <c>; (2) rho = (0 1 2)(3 7 11)(4 8 9)(5 6 10) is left
multiplication by c; (3) which left/right multiplications preserve the set of site triples carrying skeleton triangles
(read off graph A), and which preserve the graph (as automorphisms acting on sites)."""
import itertools, numpy as np, networkx as nx
from scipy.sparse.csgraph import connected_components
# A4 as permutations of {0,1,2,3} (V4 = double transpositions, c = 3-cycle)
def mul(p, q): return tuple(p[q[i]] for i in range(4))      # (p*q)(i) = p(q(i))
e = (0, 1, 2, 3); c = (1, 2, 0, 3)
x = (1, 0, 3, 2); y = tuple(mul(mul(c, x), (2, 0, 1, 3)))   # y = c x c^-1  (c^-1 = (2,0,1,3))
xy = mul(x, y)
cinv = (2, 0, 1, 3); assert mul(c, cinv) == e
assert mul(mul(c, y), cinv) == xy
V = [e, x, y, xy]
c2 = mul(c, c); cp = [e, c, c2]
site = {mul(V[a], cp[t]): 3 * a + t for a in range(4) for t in range(3)}
assert len(site) == 12
inv = {s: g for g, s in site.items()}
# (1) groups are left cosets of C
for a in range(4): assert {site[mul(V[a], t)] for t in cp} == {3 * a, 3 * a + 1, 3 * a + 2}
# (2) rho = left multiplication by c
rho = {0: 1, 1: 2, 2: 0, 3: 7, 7: 11, 11: 3, 4: 8, 8: 9, 9: 4, 5: 6, 6: 10, 10: 5}
print('rho == left mult by c:', all(rho[i] == site[mul(c, inv[i])] for i in range(12)))
# (3) site triples of skeleton triangles from graph A
W = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'constructions') + '/' + 'srg768_182_20261212/srg768_182_A.g6'
A = nx.to_numpy_array(nx.from_graph6_bytes(open(W, 'rb').read().strip()), nodelist=range(768))
H = np.array([[(-1) ** bin(u & z).count('1') for z in range(64)] for u in range(64)]) / 8
Wm = np.kron(np.eye(12), H); T = np.round(Wm @ A @ Wm.T, 6)
idx = [r for r in range(768) if r % 64]
nc, lab = connected_components(np.abs(T[np.ix_(idx, idx)]) > 1e-9, directed=False)
trip = {}
for cc in range(nc):
    mem = [idx[k] // 64 for k in np.flatnonzero(lab == cc)]
    if len(mem) == 3 and len(set(mem)) == 3 and len({s // 3 for s in mem}) == 3:
        key = frozenset(mem); trip[key] = trip.get(key, 0) + 1
print('site triples (distinct groups) carrying triangles:', len(trip), ' multiplicities', sorted(set(trip.values())),
      ' total triples with sites in 3 distinct groups:', sum(1 for t in itertools.combinations(range(12), 3) if len({s // 3 for s in t}) == 3))
G = [mul(v, t) for v in V for t in cp]
for side in ('left', 'right'):
    good = [g for g in G if all(frozenset(site[mul(g, inv[s]) if side == 'left' else mul(inv[s], g)] for s in t) in trip for t in trip)]
    print(side, 'multiplications preserving the triangle triples:', len(good))
