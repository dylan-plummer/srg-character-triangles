"""Flat-block screen allowing signed Hadamard squares besides triangles (as in the 576/250 construction).
A square is [[(r-w) I_2, w H], [w H^T, (s+w) I_2]] with H a 2x2 Hadamard matrix: eigenvalues r, r, s, s (needs r-s = 3w).
Each square character has 2 couplings (both into the other site's block); a square has an odd number of negative couplings.
Global counts: T- negative triangles, T+ positive triangles, X squares:
  sum_i b-_i = 3 T- + 2 X,  sum_i b+_i = 3 T+ + 2 X,  multiplicity of r: phi_r + sum_i a_i + 2 T- + T+ + 2 X = f_r,
  parity: sum_{i<j} nu_ij = T- + X (mod 2) when all block parities are determined.
Site types (Parseval, locally feasible for 2^m <= 64) are those of the triangle screen (../stageG_m56_local.json,
../stageG_candidates.json); the quotient traces are unchanged."""
import json
from ortools.sat.python import cp_model
loc = json.load(open('../stageG_m56_local.json'))
cand = json.load(open('../stageG_candidates.json'))
for c in cand: c['local'] = 'UNTESTED'
checked = {(tuple(c['row']), c['m']) for c in loc}
pool = [c for c in loc if c['local'] != 'INFEASIBLE'] + [c for c in cand if (tuple(c['row']), c['m']) not in checked]
live = {}
for c in pool: live.setdefault((tuple(c['row']), c['m']), []).append(c)
locdead = {(tuple(c['row']), c['m']) for c in loc} - {(tuple(c['row']), c['m']) for c in loc if c['local'] != 'INFEASIBLE'}
res = []
for (row, m), cs in sorted(live.items()):
    v, k, l, mu = row; c0 = cs[0]; n, w, r, s = c0['n'], c0['w'], c0['r'], c0['s']; N = 2 ** m
    f_r = (-k - (v - 1) * s) // (r - s)
    degs = []
    for d in range(0, N + 1):
        if (d * (N - d)) % (w * w): continue
        e = d * (N - d) // (w * w)
        nus = [nu for nu in range(e + 1) if d + w * (e - 2 * nu) in (0, N)]
        if not nus: continue
        par = {x % 2 for x in nus}; degs.append((d, e, par.pop() if len(par) == 1 else None))
    tight = {2 ** (m - 3), N - 2 ** (m - 3)} if w == 2 ** (m - 3) else set()   # cosets and their complements
    reach = {(0, 0, 0, 0, 0, 0)}
    for _ in range(n - 1):
        reach = {(a + d, b + e, q + d * d, p + (pp == 1), x + (pp is None), y + (e > 0 and d not in tight)) for a, b, q, p, x, y in reach
                 for d, e, pp in degs if a + d <= k and b + e <= 2 * (N - 1)}
    types = []
    for c in cs:
        for sd, E, sq, P, X, Y in reach:
            if k - sd == c['k0'] and E == 2 * c['tri']:
                types.append(dict(k0=c['k0'], sq=sq, P=P, X=X, Y=int(Y > 0), a_r=c['a_r'], bm=c['bm'], bp=c['tri'] - c['bm']))
    types = [dict(t) for t in {tuple(sorted(t.items())) for t in types}]
    md = cp_model.CpModel()
    nt = [md.NewIntVar(0, n, '') for _ in types]; pr = md.NewIntVar(0, n - 1, ''); ps = md.NewIntVar(0, n - 1, '')
    Tm, Tp, Xs = (md.NewIntVar(0, 10 ** 6, nm) for nm in ('Tm', 'Tp', 'X'))
    md.Add(sum(nt) == n); md.Add(pr + ps == n - 1)
    md.Add(sum(t['k0'] * x for t, x in zip(types, nt)) == k + r * pr + s * ps)
    md.Add(sum((t['k0'] ** 2 + t['sq']) * x for t, x in zip(types, nt)) == k * k + r * r * pr + s * s * ps)
    md.Add(sum(t['bm'] * x for t, x in zip(types, nt)) == 3 * Tm + 2 * Xs)
    md.Add(sum(t['bp'] * x for t, x in zip(types, nt)) == 3 * Tp + 2 * Xs)
    md.Add(pr + sum(t['a_r'] * x for t, x in zip(types, nt)) + 2 * Tm + Tp + 2 * Xs == f_r)
    z1 = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(t['P'] * x for t, x in zip(types, nt)) == 2 * z1)
    wild = md.NewIntVar(0, 10 ** 7, ''); md.Add(wild == sum(t['X'] * x for t, x in zip(types, nt)))
    nw = md.NewBoolVar(''); md.Add(wild == 0).OnlyEnforceIf(nw); md.Add(wild >= 1).OnlyEnforceIf(nw.Not())
    z4 = md.NewIntVar(0, 10 ** 7, ''); md.Add(z1 + Tm + Xs == 2 * z4).OnlyEnforceIf(nw)
    md.Add(Xs >= 1)                                     # at least one square (pure-triangle case = original screen)
    md.Add(Xs <= 10 ** 5 * sum(t['Y'] * x for t, x in zip(types, nt)))   # squares need non-coset blocks
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 120
    st = sv.StatusName(sv.Solve(md))
    wit = None
    if st in ('OPTIMAL', 'FEASIBLE'):
        wit = dict(Tm=sv.Value(Tm), Tp=sv.Value(Tp), X=sv.Value(Xs), types=[(t['k0'], t['a_r'], t['bm'], t['bp'], sv.Value(x)) for t, x in zip(types, nt) if sv.Value(x)])
    print(f'srg{row} m={m} n={n} w={w}: {len(types)} types -> {st}' + (f'  T-={wit["Tm"]} T+={wit["Tp"]} X={wit["X"]} (|D|,a_r,b-,b+,count)={wit["types"]}' if wit else ''), flush=True)
    res.append(dict(row=row, m=m, status=st, witness=wit))
json.dump(res, open('stageS.json', 'w'), indent=1)
print('local-dead (no square changes this):', sorted(locdead))
