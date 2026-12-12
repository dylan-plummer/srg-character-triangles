"""Exact local check for every stageG candidate: does D in F_2^m \\ {0}, |D| = k0, exist whose character sums take
the value r exactly a_r times, s exactly a_s times, r-w exactly b- times and s+w exactly b+ times?
(Counts only; which characters are isolated is left free, so this is weaker than the lift-aware stageC model.)
Results cached per distinct (m, k0, value->count) spectrum. INFEASIBLE re-checked with presolve off."""
import json, sys
from ortools.sat.python import cp_model
C = json.load(open('stageG_survivors.json'))
def solve(m, k0, spec, presolve=True, tl=90):
    N = 2 ** m; md = cp_model.CpModel()
    x = [None] + [md.NewBoolVar(f'x{z}') for z in range(1, N)]
    md.Add(sum(x[1:]) == k0)
    vals = sorted(spec); ind = {v: [] for v in vals}
    for u in range(1, N):
        lam = sum((1 if bin(u & z).count('1') % 2 == 0 else -1) * x[z] for z in range(1, N))
        o = [md.NewBoolVar('') for _ in vals]; md.AddExactlyOne(o)
        md.Add(lam == sum(v * b for v, b in zip(vals, o)))
        for v, b in zip(vals, o): ind[v].append(b)
    for v in vals: md.Add(sum(ind[v]) == spec[v])
    # symmetry: fix one element of D in a GL-orbit representative position
    if k0: md.Add(x[1] == 1)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = tl
    if not presolve: sv.parameters.cp_model_presolve = False
    st = sv.StatusName(sv.Solve(md))
    D = [z for z in range(1, N) if sv.Value(x[z])] if st in ('OPTIMAL', 'FEASIBLE') else None
    return st, D
cache = {}; out = []
for c in C:
    spec = {}
    for v, cnt in ((c['r'], c['a_r']), (c['s'], c['iso'] - c['a_r']), (c['r'] - c['w'], c['bm']), (c['s'] + c['w'], c['tri'] - c['bm'])):
        if cnt: spec[v] = spec.get(v, 0) + cnt
    key = (c['m'], c['k0'], tuple(sorted(spec.items())))
    if key not in cache:
        st, D = solve(c['m'], c['k0'], spec)
        if st == 'INFEASIBLE' and solve(c['m'], c['k0'], spec, presolve=False)[0] != 'INFEASIBLE': st = 'DISAGREE'
        cache[key] = (st, D)
        print(f"m={c['m']} k0={c['k0']} spectrum={dict(sorted(spec.items()))}: {st}", flush=True)
    c['local'] = cache[key][0]; c['D'] = cache[key][1]; out.append(c)
json.dump(out, open('stageG2s.json', 'w'))
rows = {}
for c in out: rows.setdefault((tuple(c['row']), c['m']), []).append(c['local'])
print('\nSUMMARY (row, m): statuses')
for (row, m), sts in sorted(rows.items()):
    tag = 'LIVE' if any(s in ('OPTIMAL', 'FEASIBLE') for s in sts) else ('UNKNOWN' if any(s in ('UNKNOWN', 'DISAGREE') for s in sts) else 'dead')
    print(f'srg{row} m={m}: {tag}  {sorted(set(sts))}')
