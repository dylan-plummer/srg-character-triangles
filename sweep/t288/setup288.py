"""Unique 8-plane configuration C in F_2^5 (pairwise meeting in one point, uncovered line {14,21,27}).
Outputs: the planes, the point labels (pairs of planes), the Fano structure F^C(a) on the other 7 planes for each
plane a, the permutation group induced by Aut(C) <= GL(5,2) on the 8 planes, and every local set D compatible with C
for 288/41 (|D|=9, r=5, s=-7, w=4) and 288/42 (|D|=10, r=6, s=-6, w=4): lambda in {r,s} on the uncovered line and
in {r-w, s+w} on the 28 covered points. Each D is recorded by its lambda pattern on the 28 pairs of planes."""
import json, itertools, igraph as ig
from ortools.sat.python import cp_model
cls = json.load(open('plane8_classes.json')); assert len(cls) == 1
C = [frozenset(P) for P in cls[0]]
pts = list(range(1, 32))
pair_of = {}
for a, b in itertools.combinations(range(8), 2):
    (p,) = tuple(C[a] & C[b]); pair_of[p] = (a, b)
unc = sorted(set(pts) - set(pair_of)); print('uncovered', unc)
point = {v: k for k, v in pair_of.items()}
def P(a, b): return point[(min(a, b), max(a, b))]
# Fano structure at plane a on the other 7 planes: triples {b,c,d} with P(a,b)^P(a,c)=P(a,d)
fano = {a: sorted({tuple(sorted((b, c, d))) for b, c, d in itertools.permutations([x for x in range(8) if x != a], 3)
                   if P(a, b) ^ P(a, c) == P(a, d)}) for a in range(8)}
for a in range(8): assert len(fano[a]) == 7
# Aut(C): linear maps of F_2^5 permuting the planes. Use the incidence graph of PG(4,2) (points + lines) plus 8 plane vertices.
lines = sorted({frozenset({x, y, x ^ y}) for x in pts for y in pts if x < y}, key=sorted)
E = [(p - 1, 31 + i) for i, l in enumerate(lines) for p in l] + [(p - 1, 31 + len(lines) + a) for a in range(8) for p in C[a]]
g = ig.Graph(n=31 + len(lines) + 8, edges=E)
col = [0] * 31 + [1] * len(lines) + [2] * 8
gens = g.automorphism_group(color=col) if hasattr(g, 'automorphism_group') else None
off = 31 + len(lines)
perms = [tuple(gg[off + a] - off for a in range(8)) for gg in gens]
# close the group on 8 planes
grp = {tuple(range(8))}; frontier = [tuple(range(8))]
while frontier:
    x = frontier.pop(); 
    for p in perms:
        y = tuple(p[x[i]] for i in range(8))
        if y not in grp: grp.add(y); frontier.append(y)
print('Aut(C) on planes: order', len(grp), ' |Aut(C)| =', g.count_automorphisms(color=col))
res = {'planes': [sorted(P_) for P_ in C], 'uncovered': unc, 'pair_point': {f'{a},{b}': p for p, (a, b) in pair_of.items()},
       'fano': fano, 'group': sorted(grp), 'D': {}}
for name, k0, r, s, w in (('288_41', 9, 5, -7, 4), ('288_42', 10, 6, -6, 4)):
    md = cp_model.CpModel(); x = {z: md.NewBoolVar('') for z in pts}; md.Add(sum(x.values()) == k0)
    lam = {u: sum((1 if bin(u & z).count('1') % 2 == 0 else -1) * x[z] for z in pts) for u in pts}
    flags = {}
    for u in pts:
        vals = (r, s) if u in unc else (r - w, s + w)
        b = md.NewBoolVar(''); md.Add(lam[u] == vals[0]).OnlyEnforceIf(b); md.Add(lam[u] == vals[1]).OnlyEnforceIf(b.Not()); flags[u] = b
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s_): super().__init__(); s_.pats = set(); s_.n = 0
        def on_solution_callback(s_):
            s_.n += 1
            s_.pats.add((tuple(s_.Value(flags[u]) for u in unc), tuple(s_.Value(flags[point[pr]]) for pr in sorted(point))))
    sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    cb = CB(); st = sv.Solve(md, cb)
    print(name, sv.StatusName(st), 'local sets D:', cb.n, ' distinct lambda patterns:', len(cb.pats))
    res['D'][name] = [[list(a), list(b)] for a, b in sorted(cb.pats)]
res['pairs'] = [list(pr) for pr in sorted(point)]
json.dump(res, open('setup288.json', 'w'))
