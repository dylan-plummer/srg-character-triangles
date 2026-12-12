"""Flat-block screen with K_t components (open question 2): every non-constant, non-isolated character lies in a
component that is a signed K_t switching-equivalent to all -w (diagonal r-w, eigenvalues r^(t-1) s) or all +w
(diagonal s+w, eigenvalues r s^(t-1)); gap r - s = t w. Sites carry Cayley graphs, blocks are w-flat.
Per site: component characters = sum_j N_ij / (t-1) (each has t-1 couplings at t-1 different sites).
Steps: (1) Parseval on D_i; (2) quotient traces + multiplicity  phi_r + sum_i (a_i + ((t-1) b-_i + b+_i)/t) = f_r,
sum b-, sum b+ divisible by t; (3) parity: for odd t the number of negative edges of a component has the parity of
C(t,2) for negative and 0 for positive components, so sum_{i<j} nu_ij = (#negative components) C(t,2) mod 2
(blocks' nu parity fixed by degree when w | 2^(m-2)); for even t no constraint. Usage: stageK.py t"""
import sys, csv, math, json, pathlib
from ortools.sat.python import cp_model
t = int(sys.argv[1])
TAB = pathlib.Path(__file__).resolve().parents[2] / 'data' / 'brouwer_table_snapshot_20261209.csv'
rows = []
for r in csv.reader(open(TAB)):
    try: rows.append((r[0],) + tuple(map(int, r[1:5])))
    except Exception: pass
out = []
for st, v, k, l, mu in rows:
    if st != '?': continue
    Dd = (l - mu) ** 2 + 4 * (k - mu); sq = math.isqrt(Dd)
    if sq * sq != Dd: continue
    r, s = (l - mu + sq) // 2, (l - mu - sq) // 2
    if (r - s) % t: continue
    w = (r - s) // t
    f_r = (-k - (v - 1) * s) // (r - s)
    for m in range(2, 11):
        N = 2 ** m
        if v % N or v // N < t: continue
        n = v // N
        degs = []
        for d in range(0, N + 1):
            if (d * (N - d)) % (w * w): continue
            e = d * (N - d) // (w * w)
            nus = [nu for nu in range(e + 1) if d + w * (e - 2 * nu) in (0, N)]
            if not nus: continue
            par = {x % 2 for x in nus}
            degs.append((d, e, par.pop() if len(par) == 1 else None))
        reach = {(0, 0, 0, 0, 0)}
        for _ in range(n - 1):
            reach = {(a + d, b + e, q + d * d, p + (pp == 1), x + (pp is None)) for a, b, q, p, x in reach
                     for d, e, pp in degs if a + d <= k and b + e <= (t - 1) * (N - 1)}
        types = []
        for sd, E, sqd, P, X in reach:
            k0 = k - sd
            if not 0 <= k0 <= N - 1 or E % (t - 1): continue
            comp = E // (t - 1); iso = N - 1 - comp
            vals = (r, s, r - w, s + w)
            for a_r in range(iso + 1):
                for bm in range(comp + 1):
                    a_s, bp = iso - a_r, comp - bm
                    cnt = (a_r, a_s, bm, bp)
                    if any(c and ((x - k0) % 2 or abs(x) > k0) for x, c in zip(vals, cnt)): continue
                    if sum(x * c for x, c in zip(vals, cnt)) != -k0: continue
                    if sum(x * x * c for x, c in zip(vals, cnt)) != N * k0 - k0 * k0: continue
                    types.append(dict(k0=k0, sq=sqd, P=P, X=X, comp=comp, a_r=a_r, bm=bm, bp=bp))
        if not types: continue
        md = cp_model.CpModel()
        nt = [md.NewIntVar(0, n, '') for _ in types]; pr = md.NewIntVar(0, n - 1, ''); ps = md.NewIntVar(0, n - 1, '')
        md.Add(sum(nt) == n); md.Add(pr + ps == n - 1)
        md.Add(sum(tp['k0'] * x for tp, x in zip(types, nt)) == k + r * pr + s * ps)
        md.Add(sum((tp['k0'] ** 2 + tp['sq']) * x for tp, x in zip(types, nt)) == k * k + r * r * pr + s * s * ps)
        md.Add(t * pr + sum((t * tp['a_r'] + (t - 1) * tp['bm'] + tp['bp']) * x for tp, x in zip(types, nt)) == t * f_r)
        zm = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['bm'] * x for tp, x in zip(types, nt)) == t * zm)
        zp = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['bp'] * x for tp, x in zip(types, nt)) == t * zp)
        if t % 2 == 1:
            z1 = md.NewIntVar(0, 10 ** 7, ''); md.Add(sum(tp['P'] * x for tp, x in zip(types, nt)) == 2 * z1)
            wild = md.NewIntVar(0, 10 ** 7, ''); md.Add(wild == sum(tp['X'] * x for tp, x in zip(types, nt)))
            nw = md.NewBoolVar(''); md.Add(wild == 0).OnlyEnforceIf(nw); md.Add(wild >= 1).OnlyEnforceIf(nw.Not())
            z4 = md.NewIntVar(0, 10 ** 7, '')
            md.Add(z1 + ((t * (t - 1) // 2) % 2) * zm == 2 * z4).OnlyEnforceIf(nw)
        sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 120
        stt = sv.StatusName(sv.Solve(md))
        used = [types[i] for i, x in enumerate(nt) if stt in ('OPTIMAL', 'FEASIBLE') and sv.Value(x)]
        print(f't={t} srg({v},{k},{l},{mu}) m={m} n={n} w={w}: {len(types)} site types -> {stt}', flush=True)
        out.append(dict(row=[v, k, l, mu], m=m, n=n, w=w, r=r, s=s, status=stt, types=types, witness=used))
json.dump(out, open(f'stageK_t{t}.json', 'w'))
