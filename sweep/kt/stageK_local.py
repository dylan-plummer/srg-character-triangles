"""Step 4 for the K_t screen: exact local search (value counts) for each site type of each survivor with 2^m <= 64,
then the step-2/3 integer program again with only the locally feasible types. Usage: stageK_local.py t"""
import sys, json
from ortools.sat.python import cp_model
t = int(sys.argv[1])
C = json.load(open(f'stageK_t{t}.json'))
cache = {}
def local(m, k0, spec):
    key = (m, k0, tuple(sorted(spec.items())))
    if key in cache: return cache[key]
    N = 2 ** m; res = None
    for presolve in (True, False):
        md = cp_model.CpModel(); x = [None] + [md.NewBoolVar('') for _ in range(1, N)]
        md.Add(sum(x[1:]) == k0); ind = {v: [] for v in spec}
        for u in range(1, N):
            lam = sum((1 if bin(u & z).count('1') % 2 == 0 else -1) * x[z] for z in range(1, N))
            o = {v: md.NewBoolVar('') for v in spec}; md.AddExactlyOne(o.values())
            md.Add(lam == sum(v * b for v, b in o.items()))
            for v in spec: ind[v].append(o[v])
        for v, c in spec.items(): md.Add(sum(ind[v]) == c)
        if k0: md.Add(x[1] == 1)
        sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 120
        if not presolve: sv.parameters.cp_model_presolve = False
        st = sv.StatusName(sv.Solve(md))
        if st != 'INFEASIBLE' or res is None: res = st
        if st != 'INFEASIBLE': break
    cache[key] = res; return res
for c in C:
    if c['status'] not in ('OPTIMAL', 'FEASIBLE') or c['m'] > 6: continue
    r, s, w, m, n = c['r'], c['s'], c['w'], c['m'], c['n']
    N = 2 ** m; feas = []
    for tp in c['types']:
        iso = N - 1 - tp['comp']; spec = {}
        for v, cnt in ((r, tp['a_r']), (s, iso - tp['a_r']), (r - w, tp['bm']), (s + w, tp['bp'])):
            if cnt: spec[v] = spec.get(v, 0) + cnt
        st = local(m, tp['k0'], spec)
        if st != 'INFEASIBLE': feas.append(tp)
    v, k, l, mu = c['row']; f_r = (-k - (v - 1) * s) // (r - s)
    if feas:
        md = cp_model.CpModel(); nt = [md.NewIntVar(0, n, '') for _ in feas]; pr = md.NewIntVar(0, n - 1, ''); ps = md.NewIntVar(0, n - 1, '')
        md.Add(sum(nt) == n); md.Add(pr + ps == n - 1)
        md.Add(sum(tp['k0'] * x for tp, x in zip(feas, nt)) == k + r * pr + s * ps)
        md.Add(sum((tp['k0'] ** 2 + tp['sq']) * x for tp, x in zip(feas, nt)) == k * k + r * r * pr + s * s * ps)
        md.Add(t * pr + sum((t * tp['a_r'] + (t - 1) * tp['bm'] + tp['bp']) * x for tp, x in zip(feas, nt)) == t * f_r)
        zm = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['bm'] * x for tp, x in zip(feas, nt)) == t * zm)
        zp = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['bp'] * x for tp, x in zip(feas, nt)) == t * zp)
        if t % 2 == 1:
            z1 = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['P'] * x for tp, x in zip(feas, nt)) == 2 * z1)
            wild = md.NewIntVar(0, 10 ** 7, ''); md.Add(wild == sum(tp['X'] * x for tp, x in zip(feas, nt)))
            nw = md.NewBoolVar(''); md.Add(wild == 0).OnlyEnforceIf(nw); md.Add(wild >= 1).OnlyEnforceIf(nw.Not())
            z4 = md.NewIntVar(0, 10 ** 7, ''); md.Add(z1 + ((t * (t - 1) // 2) % 2) * zm == 2 * z4).OnlyEnforceIf(nw)
        sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 120
        st = sv.StatusName(sv.Solve(md))
        wit = [(tp['k0'], tp['comp'], tp['a_r'], tp['bm'], sv.Value(x)) for tp, x in zip(feas, nt) if st in ('OPTIMAL', 'FEASIBLE') and sv.Value(x)]
    else:
        st, wit = 'INFEASIBLE (no local site)', None
    print(f"t={t} srg({v},{k},{l},{mu}) m={m} n={n} w={w}: {len(feas)}/{len(c['types'])} locally feasible types -> {st}" + (f"  e.g. (|D|,comp,a_r,b-,count)={wit}" if wit else ''), flush=True)
