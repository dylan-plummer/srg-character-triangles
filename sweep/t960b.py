"""960/137 local test, second formulation. Type (a_r,b-)=(1,0): lambda = 17 at one character u0, 1 on the 49
triangle characters T, -7 on 13. Every plane Pi of the cover has Pi\\0 inside T, which is equivalent to
|D cap Pi^perp| = 4 together with lambda = 1 on Pi. Symmetry breaking: u0 = 32 (GL(6,2) is transitive on non-zero
vectors). Plane multiplicities 0..2. Type (0,3) (lambda 9 on 3 triangle characters) handled by --type03."""
import itertools, sys
from ortools.sat.python import cp_model
t03 = '--type03' in sys.argv
N = 64
subs = sorted({frozenset({a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c}) for a, b, c in itertools.combinations(range(1, N), 3)
               if len({a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c}) == 7}, key=sorted)
md = cp_model.CpModel()
x = [None] + [md.NewBoolVar(f'x{z}') for z in range(1, N)]
md.Add(sum(x[1:]) == 25)
lamv = {}
vals = (9, 1, -7) if t03 else (17, 1, -7)
o = {}
for u in range(1, N):
    lam = sum((1 if bin(u & z).count('1') % 2 == 0 else -1) * x[z] for z in range(1, N))
    o[u] = {v: md.NewBoolVar('') for v in vals}; md.AddExactlyOne(o[u].values())
    md.Add(lam == sum(v * b for v, b in o[u].items()))
if t03:
    md.Add(sum(o[u][9] for u in o) == 3); md.Add(sum(o[u][-7] for u in o) == 14); md.Add(sum(o[u][1] for u in o) == 46)
    tri = {u: md.NewBoolVar('') for u in o}
    for u in o: md.Add(tri[u] == 1 - o[u][-7])
    md.Add(o[32][-7] == 1)
else:
    md.Add(o[32][17] == 1); md.Add(sum(o[u][17] for u in o) == 1); md.Add(sum(o[u][1] for u in o) == 49)
    tri = {u: o[u][1] for u in o}
p = [md.NewIntVar(0, 2, '') for _ in subs]
md.Add(sum(p) == 14)
for u in range(1, N):
    md.Add(sum(p[i] for i, S in enumerate(subs) if u in S) == 2 * tri[u])
for i, S in enumerate(subs):            # a used plane lies inside T
    for u in S:
        md.Add(tri[u] == 1).OnlyEnforceIf(md.NewBoolVar('') if False else None) if False else None
    b = md.NewBoolVar(''); md.Add(p[i] >= 1).OnlyEnforceIf(b); md.Add(p[i] == 0).OnlyEnforceIf(b.Not())
    for u in S: md.AddImplication(b, tri[u])
sv = cp_model.CpSolver(); sv.parameters.num_workers = 6; sv.parameters.max_time_in_seconds = 2400
if "--nopresolve" in sys.argv: sv.parameters.cp_model_presolve = False
st = sv.StatusName(sv.Solve(md)); print('type', '(0,3)' if t03 else '(1,0)', 'status', st, round(sv.WallTime(), 1), flush=True)
if st in ('OPTIMAL', 'FEASIBLE'):
    print('D', [z for z in range(1, N) if sv.Value(x[z])])
    print('planes', [sorted(S) for i, S in enumerate(subs) for _ in range(sv.Value(p[i]))])
