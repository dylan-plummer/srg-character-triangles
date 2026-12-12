"""Stage P: stage H plus BLOCK PARITY.
For a w-flat block of degree delta with e = delta(2^m - delta)/w^2 couplings, nu of them negative, origin parity
(Lemma 3.4 at the vertex pair (0,0)) gives delta + w(e - 2 nu) in {0, 2^m}. Allowed nu: integers in [0, e]. If no nu
is allowed the degree is impossible; if all allowed nu have one parity, the block parity pi(delta) is determined.
Each coupling lies in exactly one triangle, so  #(triangles with product -1) = sum over blocks of nu  (mod 2).
Each block is seen from both ends: with P_i = #(odd blocks at site i), #odd blocks = sum_i P_i / 2.
Condition (when no block of undetermined parity occurs):  sum_i P_i / 2 + sum_i b-_i / 3 = 0 (mod 2).
Site types: from stageG_m56_local.json (exact local status) for m <= 6, from stageG_candidates.json for m >= 7."""
import json
from ortools.sat.python import cp_model
loc = json.load(open('stageG_m56_local.json'))
cand = json.load(open('stageG_candidates.json'))
for c in cand: c['local'] = 'UNTESTED'
pool = [c for c in loc if c['local'] != 'INFEASIBLE'] + [c for c in cand if c['m'] >= 7]
H = {(tuple(h['row']), h['m']) for h in json.load(open('stageH.json')) if h['status'] != 'INFEASIBLE'}
live = {}
for c in pool:
    key = (tuple(c['row']), c['m'])
    if key in H: live.setdefault(key, []).append(c)
res = []
for (row, m), cs in sorted(live.items()):
    v, k, l, mu = row; c0 = cs[0]; n, w, r, s = c0['n'], c0['w'], c0['r'], c0['s']; N = 2 ** m
    f_r = (-k - (v - 1) * s) // (r - s)
    deltas = []
    for d in range(0, N + 1):
        if (d * (N - d)) % (w * w): continue
        e = d * (N - d) // (w * w)
        nus = [nu for nu in range(e + 1) if d + w * (e - 2 * nu) in (0, N)]
        if not nus: continue
        par = {nu % 2 for nu in nus}
        deltas.append((d, e, (par.pop() if len(par) == 1 else None)))
    reach = {(0, 0, 0, 0, 0)}   # sum delta, E, sum delta^2, #odd, #wild
    for _ in range(n - 1):
        reach = {(a + d, b + e, q + d * d, p + (pp == 1), x + (pp is None))
                 for a, b, q, p, x in reach for d, e, pp in deltas if a + d <= k and b + e <= 2 * (N - 1)}
    types = []
    for c in cs:
        for sd, E, sq, P, X in reach:
            if k - sd == c['k0'] and E == 2 * c['tri']:
                types.append(dict(k0=c['k0'], sq=sq, P=P, X=X, tri=c['tri'], a_r=c['a_r'], bm=c['bm'], bp=c['tri'] - c['bm'], local=c['local']))
    types = [dict(t) for t in {tuple(sorted(t.items())) for t in types}]
    md = cp_model.CpModel()
    nt = [md.NewIntVar(0, n, '') for _ in types]; qr = md.NewIntVar(0, n - 1, ''); qs = md.NewIntVar(0, n - 1, '')
    md.Add(sum(nt) == n); md.Add(qr + qs == n - 1)
    md.Add(sum(t['k0'] * x for t, x in zip(types, nt)) == k + r * qr + s * qs)
    md.Add(sum((t['k0'] ** 2 + t['sq']) * x for t, x in zip(types, nt)) == k * k + r * r * qr + s * s * qs)
    md.Add(3 * qr + sum((3 * t['a_r'] + 2 * t['bm'] + t['bp']) * x for t, x in zip(types, nt)) == 3 * f_r)
    z3 = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(t['bm'] * x for t, x in zip(types, nt)) == 3 * z3)
    zp = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(t['bp'] * x for t, x in zip(types, nt)) == 3 * zp)
    z1 = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(t['P'] * x for t, x in zip(types, nt)) == 2 * z1)
    wild = md.NewIntVar(0, 10 ** 7, ''); md.Add(wild == sum(t['X'] * x for t, x in zip(types, nt)))
    nowild = md.NewBoolVar(''); md.Add(wild == 0).OnlyEnforceIf(nowild); md.Add(wild >= 1).OnlyEnforceIf(nowild.Not())
    z4 = md.NewIntVar(0, 10 ** 7, ''); md.Add(z1 + z3 == 2 * z4).OnlyEnforceIf(nowild)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 300
    st = sv.StatusName(sv.Solve(md))
    wit = [(types[i]['k0'], types[i]['sq'], types[i]['P'], types[i]['X'], types[i]['a_r'], types[i]['bm'], types[i]['local'], sv.Value(x)) for i, x in enumerate(nt) if sv.Value(x)] if st in ('OPTIMAL', 'FEASIBLE') else None
    print(f"srg{row} m={m} n={n} w={w}: {len(types)} types -> {st}" + (f"  witness (k0,sum d^2,#odd,#wild,a_r,b-,local,count)={wit}" if wit else ''), flush=True)
    res.append(dict(row=row, m=m, status=st, witness=wit))
json.dump(res, open('stageP.json', 'w'), indent=1)
