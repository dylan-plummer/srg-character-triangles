"""Stage C: does a local Cayley set D in F_2^m exist with the stage-A spectral pattern and lift structure?
x_z (z != 0) = [z in D]; y_ubar (low labels) = [label used by entries]; lambda(u) = sum_z x_z chi_u(z).
Isolated characters (h if sigma = 0, and both lifts of unused low labels): lambda in {r, s}.
Triangle characters (both lifts of used labels, and h if sigma = 2): lambda in {r-w, s+w}.
Counts per site: a_r isolated with r, b_minus triangle chars with r - w (pattern from stage A).
Exhaustive over patterns; CP-SAT is exact for these 63/127-variable models (INFEASIBLE re-checked with presolve off)."""
import json, sys
from ortools.sat.python import cp_model
A = json.load(open('stageA.json'))
def solve(T, c, pat, presolve=True):
    m, w, r, s = T['m'], T['w'], T['r'], T['s']; N = 2 ** m; h = N // 2
    md = cp_model.CpModel()
    x = {z: md.NewBoolVar(f'x{z}') for z in range(1, N)}
    y = {u: md.NewBoolVar(f'y{u}') for u in range(1, h)}
    md.Add(sum(x.values()) == c['k0']); md.Add(sum(y.values()) == 3 * c['rho'] // 2)
    vals = {'r': r, 's': s, 'm': r - w, 'p': s + w}
    cnt_ar, cnt_bm = [], []
    for u in range(1, N):
        lam = sum((1 if bin(u & z).count('1') % 2 == 0 else -1) * x[z] for z in range(1, N))
        o = {kk: md.NewBoolVar(f'o{u}{kk}') for kk in vals}
        md.AddExactlyOne(o.values())
        md.Add(lam == sum(vals[kk] * o[kk] for kk in vals))
        if u == h:
            tri = None if c['sigma'] == 0 else True
            if tri: md.Add(o['r'] + o['s'] == 0)
            else: md.Add(o['m'] + o['p'] == 0)
        else:
            yb = y[u % h]
            md.Add(o['m'] + o['p'] == 1).OnlyEnforceIf(yb)
            md.Add(o['r'] + o['s'] == 1).OnlyEnforceIf(yb.Not())
        cnt_ar.append(o['r']); cnt_bm.append(o['m'])
    md.Add(sum(cnt_ar) == pat[0]); md.Add(sum(cnt_bm) == pat[1])
    md.AddHint(x[1], 1)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 600
    if not presolve: sv.parameters.cp_model_presolve = False
    st = sv.Solve(md)
    D = sorted(z for z in x if sv.Value(x[z])) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    U = sorted(u for u in y if sv.Value(y[u])) if D else None
    return sv.StatusName(st), D, U, round(sv.WallTime(), 1)
res = []
for T in A:
    for c in T['stageA']:
        for pat in c['patterns']:
            st, D, U, t = solve(T, c, pat)
            if st == 'INFEASIBLE':
                st2 = solve(T, c, pat, presolve=False)[0]; st = st + ('' if st2 == 'INFEASIBLE' else f'/{st2}')
            line = f"srg({T['v']},{T['k']},{T['lam']},{T['mu']}) sigma={c['sigma']} rho={c['rho']} k0={c['k0']} pattern(a_r,b-)={tuple(pat)}: {st} {t}s"
            if D: line += f"  D={D}  unused low labels={sorted(set(range(1, 2 ** (T['m'] - 1))) - set(U))}"
            print(line, flush=True); res.append(dict(row=[T['v'], T['k'], T['lam'], T['mu']], case=c, pattern=pat, status=st, D=D, used=U))
json.dump(res, open('stageC.json', 'w'), indent=1)
