"""Dual form: 8 planes of PG(4,2) pairwise meeting in exactly one point, each point in at most two of them
  <=>  8 pairwise skew lines L_i = (plane_i)^perp, no three in a common hyperplane.
Enumerate up to GL(5,2) by orderly extension with canonical forms (igraph canonical_permutation on the
point-line incidence graph of PG(4,2) with the chosen lines colored)."""
import itertools, igraph as ig, json
pts = list(range(1, 32))
lines = sorted({frozenset({a, b, a ^ b}) for a in pts for b in pts if a < b}, key=sorted)
L = len(lines); idx = {l: i for i, l in enumerate(lines)}
hyper = [frozenset(p for p in pts if bin(p & h).count('1') % 2 == 0) for h in pts]   # 31 hyperplanes (15 points each)
# base incidence graph: points 0..30, lines 31..31+154
edges = [(p - 1, 31 + i) for i, l in enumerate(lines) for p in l]
base = ig.Graph(n=31 + L, edges=edges)
def canon(sel):
    """Invariant key: canonical form of the incidence graph with the chosen lines colored (inverse-permutation
    convention verified on equivalent configurations)."""
    col = [0] * 31 + [1] * L
    for i in sel: col[31 + i] = 2
    perm = base.canonical_permutation(color=col)
    pos = [0] * len(perm)
    for k, vtx in enumerate(perm): pos[vtx] = k
    newcol = [0] * len(pos)
    for vtx, c in enumerate(col): newcol[pos[vtx]] = c
    return None, (tuple(sorted(tuple(sorted((pos[a], pos[b]))) for a, b in edges)), tuple(newcol))
def ok_add(sel, j):
    lj = lines[j]
    if any(lines[i] & lj for i in sel): return False
    for i, k in itertools.combinations(sel, 2):
        span = lines[i] | lines[k]
        # the hyperplane spanned by two skew lines: smallest hyperplane containing both
        for H in hyper:
            if span <= H:
                if lj <= H: return False
                break
    return True
level = {frozenset(): ()}
for size in range(1, 9):
    nxt = {}
    for sel in level.values():
        for j in range(L):
            if j in sel or (sel and j < 0): continue
            if not ok_add(sel, j): continue
            ns = tuple(sorted(sel + (j,)))
            key = canon(ns)[1]
            if key not in nxt: nxt[key] = ns
    level = {k: v for k, v in nxt.items()}
    print('size', size, 'classes', len(level), flush=True)
    if not level: break
res = []
for sel in level.values():
    planes = [sorted(p for p in pts if all(bin(p & x).count('1') % 2 == 0 for x in lines[i])) for i in sel]
    cov = set().union(*map(set, planes)); unc = sorted(set(pts) - cov)
    print('class: uncovered', unc, 'line' if len(unc) == 3 and unc[0] ^ unc[1] == unc[2] else 'not a line')
    res.append(planes)
json.dump(res, open('plane8_classes.json', 'w'))
