"""NL9(24) = srg(576,225,84,90), m=6, n=9, w=8, r=9, s=-15 (r-w=1, s+w=-7). Site types left by the screen:
 (a) |D|=33, eight blocks of degree 24: tri=60, iso=3;   (b) |D|=17, six blocks of degree 24 and two of degree 32: tri=61, iso=2.
Every row of a flat block of degree delta is a 0/1 function on F_2^6 with mean delta/64 whose Fourier coefficients are
+-1/8 exactly on the set C of characters that the block couples at this site (|C| = 15 for delta=24, 16 for delta=32).
Site model: one such row function per block, coupling sets covering every triangle character exactly twice and no
isolated character, plus the local Cayley set D with lambda in {9,-15} on isolated and {1,-7} on triangle characters.
--pair: only test whether two degree-24 coupling sets can meet in <= 2 points."""
import sys
from ortools.sat.python import cp_model
N = 64
def chi(a, x): return 1 if bin(a & x).count('1') % 2 == 0 else -1
def rowfun(md, delta, name):
    g = [md.NewBoolVar(f'{name}g{x}') for x in range(N)]; md.Add(sum(g) == delta)
    inC = {}
    for a in range(1, N):
        W = sum(chi(a, x) * g[x] for x in range(N))
        p, m_, z = md.NewBoolVar(''), md.NewBoolVar(''), md.NewBoolVar('')
        md.AddExactlyOne([p, m_, z]); md.Add(W == 8 * p - 8 * m_); inC[a] = z.Not()
    md.Add(sum(inC.values()) == (15 if delta == 24 else 16))
    md.Add(g[0] == 1)
    return inC
md = cp_model.CpModel()
if '--pair' in sys.argv:
    C1, C2 = rowfun(md, 24, 'a'), rowfun(md, 24, 'b')
    both = [md.NewBoolVar('') for a in range(1, N)]
    for b, a in zip(both, range(1, N)): md.AddMultiplicationEquality(b, [C1[a], C2[a]])
    md.Add(sum(both) <= int(sys.argv[2]))
    label = f'pair intersection <= {sys.argv[2]}'
else:
    typ = sys.argv[1]
    degs = [24] * 8 if typ == 'a' else [24] * 6 + [32] * 2
    k0, tri = (33, 60) if typ == 'a' else (17, 61)
    Cs = [rowfun(md, d, f'b{j}') for j, d in enumerate(degs)]
    if '--fix' in sys.argv:                       # symmetry breaking: first coupling set = class representative
        import json
        rep = set(json.load(open('asets_F2_6.json'))[int(sys.argv[sys.argv.index('--fix') + 1])]['A'])
        for a in range(1, N): md.Add(Cs[0][a] == (1 if a in rep else 0))
    x = {z: md.NewBoolVar(f'x{z}') for z in range(1, N)}; md.Add(sum(x.values()) == k0)
    for a in range(1, N):
        cov = sum(C[a] for C in Cs)
        t = md.NewBoolVar('')
        md.Add(cov == 2 * t)
        lam = sum(chi(a, z) * x[z] for z in range(1, N))
        o = {v: md.NewBoolVar('') for v in (9, -15, 1, -7)}; md.AddExactlyOne(o.values())
        md.Add(lam == sum(v * b for v, b in o.items()))
        md.Add(o[1] + o[-7] == 1).OnlyEnforceIf(t); md.Add(o[9] + o[-15] == 1).OnlyEnforceIf(t.Not())
    label = f'site type ({typ})' + (f' first set = class {sys.argv[sys.argv.index("--fix") + 1]}' if '--fix' in sys.argv else '')
sv = cp_model.CpSolver(); sv.parameters.num_workers = 6; sv.parameters.max_time_in_seconds = float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 1800
if '--nopresolve' in sys.argv: sv.parameters.cp_model_presolve = False
st = sv.StatusName(sv.Solve(md)); print(label, st, round(sv.WallTime(), 1), flush=True)
