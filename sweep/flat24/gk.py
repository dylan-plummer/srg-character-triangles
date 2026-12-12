"""Degree-24 flat blocks (m=6, w=8) factor through F_2^12 -> F_2^k, k = dim span(A), as g: F_2^k -> {0,1} with
mean 3/8 and Fourier coefficients +-1/8 on exactly 15 non-zero points A spanning F_2^k (0 elsewhere).
Exact existence test for a given k with CP-SAT: Walsh sums W(a) = sum_x (-1)^{a.x} g(x) in {0, +-2^(k-3)}, exactly 15
non-zero, and A spanning (equivalently g has no non-zero period t: for every t some x has g(x) != g(x+t))."""
import sys
from ortools.sat.python import cp_model
k = int(sys.argv[1]); N = 2 ** k; amp = 2 ** (k - 3)
md = cp_model.CpModel(); g = [md.NewBoolVar(f'g{x}') for x in range(N)]
md.Add(sum(g) == 3 * N // 8)
nz = []
for a in range(1, N):
    W = sum((1 if bin(a & x).count('1') % 2 == 0 else -1) * g[x] for x in range(N))
    p, m_, z = md.NewBoolVar(''), md.NewBoolVar(''), md.NewBoolVar('')
    md.AddExactlyOne([p, m_, z]); md.Add(W == amp * p - amp * m_); nz.append(p); nz.append(m_)
md.Add(sum(nz) == 15)
for t in range(1, N):                      # no period t
    diffs = []
    for x in range(N):
        if x < (x ^ t):
            d = md.NewBoolVar(''); md.AddBoolXOr([g[x], g[x ^ t], d.Not()]); diffs.append(d)
    md.AddBoolOr(diffs)
md.Add(g[0] == 1)                          # translation normalization
sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 600
if '--nopresolve' in sys.argv: sv.parameters.cp_model_presolve = False
st = sv.StatusName(sv.Solve(md))
print('k', k, st, round(sv.WallTime(), 1), flush=True)
if st in ('OPTIMAL', 'FEASIBLE'):
    S = [x for x in range(N) if sv.Value(g[x])]; print('support', S)
    A = [a for a in range(1, N) if sum((1 if bin(a & x).count('1') % 2 == 0 else -1) for x in S) != 0]; print('A', A)
