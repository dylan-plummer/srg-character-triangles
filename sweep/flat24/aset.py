"""Classify A-sets: 15-point sets A spanning F_2^k such that some g: F_2^k -> {0,1} has mean 3/8 and Fourier
coefficients +-1/8 exactly on A. Enumerate all such g with CP-SAT (normalized: a fixed basis of F_2^k lies in A, which
is WLOG under GL(k,2)), take A, canonicalize under GL(k,2) with igraph (point-line incidence graph of PG(k-1,2), A colored;
convention perm[pos] = vertex, checked in skew.py) and also record the sign classes. Output aset_k.json."""
import sys, json, itertools, igraph as ig
from ortools.sat.python import cp_model
k = int(sys.argv[1]); N = 2 ** k; amp = 2 ** (k - 3)
pts = list(range(1, N))
lines = sorted({frozenset({a, b, a ^ b}) for a in pts for b in pts if a < b}, key=sorted)
E = [(p - 1, N - 1 + i) for i, l in enumerate(lines) for p in l]
base = ig.Graph(n=N - 1 + len(lines), edges=E)
def canon(A):
    col = [0] * (N - 1) + [1] * len(lines)
    for a in A: col[a - 1] = 2
    perm = base.canonical_permutation(color=col)
    pos = [0] * len(perm)
    for i, v in enumerate(perm): pos[v] = i
    newcol = [0] * len(pos)
    for v, c in enumerate(col): newcol[pos[v]] = c
    return tuple(sorted(tuple(sorted((pos[a], pos[b]))) for a, b in E)), tuple(newcol)
md = cp_model.CpModel(); g = [md.NewBoolVar(f'g{x}') for x in range(N)]
md.Add(sum(g) == 3 * N // 8)
inA = {}
for a in range(1, N):
    W = sum((1 if bin(a & x).count('1') % 2 == 0 else -1) * g[x] for x in range(N))
    p, m_, z = md.NewBoolVar(''), md.NewBoolVar(''), md.NewBoolVar('')
    md.AddExactlyOne([p, m_, z]); md.Add(W == amp * p - amp * m_)
    inA[a] = z.Not()
md.Add(sum(inA[a] for a in inA) == 15)
for b in range(k): md.AddBoolOr([inA[1 << b]])       # standard basis inside A (spanning + GL normalization)
classes = {}
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s_): super().__init__(); s_.n = 0; s_.seenA = set()
    def on_solution_callback(s_):
        s_.n += 1
        A = frozenset(a for a in inA if s_.Value(inA[a]))
        if A in s_.seenA: return
        s_.seenA.add(A)
        key = canon(A)
        if key not in classes: classes[key] = sorted(A)
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
sv.parameters.max_time_in_seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 3000
cb = CB(); st = sv.Solve(md, cb)
print(f'k={k}: status {sv.StatusName(st)}, g solutions {cb.n}, distinct A {len(cb.seenA)}, GL-classes {len(classes)}', flush=True)
json.dump(list(classes.values()), open(f'aset_{k}.json', 'w'))
for A in classes.values():
    sp = set([0])
    for a in A: sp |= {x ^ a for x in sp}
    lines_in = sum(1 for l in lines if l <= set(A))
    print('  A', A, ' internal lines', lines_in)
