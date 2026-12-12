"""Global search for 288/41 and 288/42 given the unique local plane configuration C.
Sites V = {0..8}. sigma_i : V\\{i} -> planes {0..7} (bijection), taken modulo Aut(C) (168, acting on the planes).
Fano consistency: for every pair i,j the Fano structure on V\\{i,j} read at site i (through plane sigma_i(j)) equals
the one read at site j. Backtracking over sites 1..8 with full pairwise checks. Then lambda: every site i picks a
local pattern from setup288.json (lambda class on the 28 plane pairs), and each triple {i,j,k} needs the same class at
its three characters. Then signs: one linear functional q_ij on each Fano plane F_ij (0 or the complement of a line)
with q_ij(k)+q_ik(j)+q_jk(i) = [triple negative] for all 84 triples; solved over F_2."""
import json, itertools, sys
from ortools.sat.python import cp_model
S = json.load(open('setup288.json'))
fanoC = {int(a): [tuple(t) for t in v] for a, v in S['fano'].items()}
G = [tuple(g) for g in S['group']]
V = list(range(9))
perms8 = list(itertools.permutations(range(8)))
# coset representatives of Aut(C) \ Sym(8): canonical = lexicographically smallest of {g o sigma}
def canon(sig):  # sig: tuple over sorted(V\{i}) -> plane
    return min(tuple(g[x] for x in sig) for g in G)
reps = sorted({canon(p) for p in perms8}); print('labelings mod Aut(C):', len(reps), flush=True)
def fano_at(i, sig, j):
    others = [x for x in V if x != i]; inv = {sig[t]: others[t] for t in range(8)}
    a = sig[others.index(j)]
    return frozenset(frozenset(inv[b] for b in tri) for tri in fanoC[a])
sols = []
def bt(assign):
    i = len(assign)
    if i == 9:
        sols.append(list(assign)); return
    for sig in (reps if i else [reps[0]]):
        ok = True
        for j in range(i):
            if fano_at(i, sig, j) != fano_at(j, assign[j], i): ok = False; break
        if ok:
            assign.append(sig); bt(assign); assign.pop()
        if len(sols) > 2000: return
bt([])
print('consistent labelings (site 0 fixed, each site mod Aut(C)):', len(sols), flush=True)
json.dump(sols, open('labelings288.json', 'w'))
