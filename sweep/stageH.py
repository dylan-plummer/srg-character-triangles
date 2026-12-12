"""Stage H (block-type free): quotient traces + global multiplicity over site types.
Site type = (k0, sum_j delta_ij, sum_j delta_ij^2, tri, a_r, b-) with a locally feasible (or UNKNOWN) Cayley set from stageG2.
Q = diag(k0_i) + (delta_ij) has row sums k and nontrivial eigenvalues r (q_r times), s (q_s times):
   sum_i k0_i = k + q_r r + q_s s,   sum_i (k0_i^2 + sum_j delta_ij^2) = k^2 + q_r r^2 + q_s s^2,
multiplicity of r:  q_r + sum_i (a_r + (2 b- + b+)/3) = f_r,  and sum b-, sum b+ divisible by 3.
Also sum_i (sum_j delta_ij) is even (each block counted from both ends with the same degree) -- automatic.
CP-SAT integer model over the counts of site types; prints feasible rows with one witness distribution."""
import json, math
from ortools.sat.python import cp_model
G = json.load(open('stageG_candidates.json'))
for c in G: c['local'] = 'UNKNOWN'   # local check deferred to survivors
live = {}
for c in G:
    if c['local'] in ('OPTIMAL', 'FEASIBLE', 'UNKNOWN', 'DISAGREE'):
        live.setdefault((tuple(c['row']), c['m']), []).append(c)
res = []
for (row, m), cs in sorted(live.items()):
    v, k, l, mu = row; c0 = cs[0]; n, w, r, s = c0['n'], c0['w'], c0['r'], c0['s']; N = 2 ** m
    f_r = (-k - (v - 1) * s) // (r - s)
    deltas = [(d, d * (N - d) // (w * w)) for d in range(0, N + 1) if (d * (N - d)) % (w * w) == 0]
    reach = {(0, 0, 0)}
    for _ in range(n - 1):
        reach = {(a + d, b + e, q + d * d) for a, b, q in reach for d, e in deltas if a + d <= k and b + e <= 2 * (N - 1)}
    types = []
    for c in cs:
        for sd, E, sq in reach:
            if k - sd == c['k0'] and E == 2 * c['tri']:
                types.append(dict(k0=c['k0'], sq=sq, tri=c['tri'], a_r=c['a_r'], bm=c['bm'], bp=c['tri'] - c['bm'], local=c['local']))
    types = [dict(t) for t in {tuple(sorted(t.items())) for t in types}]
    md = cp_model.CpModel()
    nt = [md.NewIntVar(0, n, '') for _ in types]; qr = md.NewIntVar(0, n - 1, 'qr'); qs = md.NewIntVar(0, n - 1, 'qs')
    md.Add(sum(nt) == n); md.Add(qr + qs == n - 1)
    md.Add(sum(t['k0'] * x for t, x in zip(types, nt)) == k + r * qr + s * qs)
    md.Add(sum((t['k0'] ** 2 + t['sq']) * x for t, x in zip(types, nt)) == k * k + r * r * qr + s * s * qs)
    md.Add(3 * qr + sum((3 * t['a_r'] + 2 * t['bm'] + t['bp']) * x for t, x in zip(types, nt)) == 3 * f_r)
    for key in ('bm', 'bp'):
        z = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(t[key] * x for t, x in zip(types, nt)) == 3 * z)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 120
    st = sv.StatusName(sv.Solve(md))
    wit = None
    if st in ('OPTIMAL', 'FEASIBLE'):
        wit = dict(q_r=sv.Value(qr), types=[(types[i]['k0'], types[i]['sq'], types[i]['tri'], types[i]['a_r'], types[i]['bm'], sv.Value(x)) for i, x in enumerate(nt) if sv.Value(x)])
    print(f'srg{row} m={m} n={n} w={w}: {len(types)} site types -> {st}' + (f'  witness q_r={wit["q_r"]} (k0,sum d^2,tri,a_r,b-,count)={wit["types"]}' if wit else ''), flush=True)
    res.append(dict(row=row, m=m, n=n, status=st, witness=wit, ntypes=len(types)))
json.dump(res, open('stageH.json', 'w'), indent=1)
