"""Stage A': non-uniform sites. Each site has a type tau = (sigma, rho, k0, a_r, b_minus) with k0 + w rho = k,
Parseval-feasible pattern, rho even, 3rho/2 <= 2^(m-1)-1, delta = (rho-sigma)/2 <= n-1-sigma.
Integer model over the counts n_tau (sum n): quotient traces
   sum n_tau k0 = k + q_r r + q_s s,  sum n_tau (k0^2 + w^2 (sigma + 4 delta)) = k^2 + q_r r^2 + q_s s^2,
multiplicity  q_r + sum n_tau (a_r + (2 b_minus + b_plus)/3) = f_r,  #(sigma=2 sites) = 0 mod 3,
sum n_tau b_minus = 0 mod 3, sum n_tau b_plus = 0 mod 3.  Enumerates all solutions (n_tau, q_r)."""
import json
from ortools.sat.python import cp_model
A = json.load(open('stageA.json'))
out = []
for T in A:
    m, n, w, k, r, s, fr = T['m'], T['n'], T['w'], T['k'], T['r'], T['s'], T['f_r']
    N = 2 ** m; L = N // 2 - 1
    types = []
    for sigma in (0, 2):
        for rho in range(sigma, 2 * L + 1, 2):
            if 3 * rho // 2 > L: continue
            delta = (rho - sigma) // 2
            if sigma + delta > n - 1: continue
            k0 = k - w * rho
            if not 0 <= k0 <= N - 1: continue
            tri = 3 * rho + (sigma == 2); iso = N - 1 - tri
            for a_r in range(iso + 1):
                for bm in range(tri + 1):
                    a_s, bp = iso - a_r, tri - bm
                    if a_r * r + a_s * s + bm * (r - w) + bp * (s + w) != -k0: continue
                    if a_r * r * r + a_s * s * s + bm * (r - w) ** 2 + bp * (s + w) ** 2 != N * k0 - k0 * k0: continue
                    types.append(dict(sigma=sigma, rho=rho, delta=delta, k0=k0, a_r=a_r, bm=bm, bp=bp))
    md = cp_model.CpModel()
    nt = [md.NewIntVar(0, n, f'n{i}') for i in range(len(types))]
    qr = md.NewIntVar(0, n - 1, 'qr'); qs = md.NewIntVar(0, n - 1, 'qs')
    md.Add(sum(nt) == n); md.Add(qr + qs == n - 1)
    md.Add(sum(t['k0'] * x for t, x in zip(types, nt)) == k + r * qr + s * qs)
    md.Add(sum((t['k0'] ** 2 + w * w * (t['sigma'] + 4 * t['delta'])) * x for t, x in zip(types, nt)) == k * k + r * r * qr + s * s * qs)
    md.Add(3 * qr + sum((3 * t['a_r'] + 2 * t['bm'] + t['bp']) * x for t, x in zip(types, nt)) == 3 * fr)
    for key in ('bm', 'bp'):
        z = md.NewIntVar(0, 10 ** 6, key); md.Add(sum(t[key] * x for t, x in zip(types, nt)) == 3 * z)
    z2 = md.NewIntVar(0, n, 'z2'); md.Add(sum(x for t, x in zip(types, nt) if t['sigma'] == 2) == 3 * z2)
    class C(cp_model.CpSolverSolutionCallback):
        def __init__(s_): super().__init__(); s_.sols = []
        def on_solution_callback(s_):
            s_.sols.append(({i: s_.Value(x) for i, x in enumerate(nt) if s_.Value(x)}, s_.Value(qr)))
    sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    cb = C(); st = sv.Solve(md, cb)
    used = sorted({i for sol, _ in cb.sols for i in sol})
    print(f"srg({T['v']},{T['k']},{T['lam']},{T['mu']}) m={m} n={n}: {len(types)} site types, {len(cb.sols)} type distributions [{sv.StatusName(st)}]; site types occurring: {[(types[i]['sigma'], types[i]['rho'], types[i]['k0'], types[i]['a_r'], types[i]['bm']) for i in used]}", flush=True)
    out.append(dict(row=[T['v'], T['k'], T['lam'], T['mu']], m=m, n=n, w=w, r=r, s=s, types=[types[i] for i in used],
                    dists=[[{str(i): c for i, c in sol.items()}, q] for sol, q in cb.sols][:200], ndists=len(cb.sols)))
json.dump(out, open('stageA2.json', 'w'), indent=1)
