"""Local-only exclusion (no assumption on the site quotient or on the number of rows per site pair).
Under Theorem 3.2 with rows of Definition 2.3: a site with rho rows has 3 rho entry ends, each used low label carries
exactly two (one triangle per lift), so 3 rho/2 low labels are used, rho even, 3rho/2 <= 2^(m-1)-1, k0 = k - w rho.
The character h is either isolated or in a triangle (both allowed). For every Parseval-feasible pattern, CP-SAT decides
whether a local Cayley set exists. A row with no feasible site type is excluded for every quotient."""
import csv, math, json
src = open('stageC.py').read().split('res = []')[0]; ns = {}; exec(src, ns)
A = json.load(open('stageA.json'))
summary = []
for T in A:
    m, n, w, k, r, s = T['m'], T['n'], T['w'], T['k'], T['r'], T['s']; N = 2 ** m; L = N // 2 - 1
    feas, tested = [], 0
    for hs in (0, 2):                    # 0: h isolated, 2: h in a triangle
        for rho in range(0, 2 * L + 1, 2):
            if 3 * rho // 2 > L: continue
            k0 = k - w * rho
            if not 0 <= k0 <= N - 1: continue
            tri = 3 * rho + (hs == 2); iso = N - 1 - tri
            for a_r in range(iso + 1):
                for bm in range(tri + 1):
                    a_s, bp = iso - a_r, tri - bm
                    if a_r * r + a_s * s + bm * (r - w) + bp * (s + w) != -k0: continue
                    if a_r * r * r + a_s * s * s + bm * (r - w) ** 2 + bp * (s + w) ** 2 != N * k0 - k0 * k0: continue
                    tested += 1
                    st, D, U, tm = ns['solve'](T, dict(sigma=hs, rho=rho, k0=k0), (a_r, bm))
                    if st == 'INFEASIBLE' and ns['solve'](T, dict(sigma=hs, rho=rho, k0=k0), (a_r, bm), presolve=False)[0] != 'INFEASIBLE':
                        st = 'DISAGREE'
                    if st != 'INFEASIBLE': feas.append(dict(h='tri' if hs else 'iso', rho=rho, k0=k0, a_r=a_r, bm=bm, status=st, D=D))
    row = (T['v'], T['k'], T['lam'], T['mu'])
    print(f"srg{row} m={m} n={n}: {tested} Parseval-feasible site types, locally feasible: "
          + ('none' if not feas else str([(f['h'], f['rho'], f['k0'], f['a_r'], f['bm'], f['status']) for f in feas])), flush=True)
    summary.append(dict(row=row, m=m, n=n, tested=tested, feasible=feas))
json.dump(summary, open('stageL.json', 'w'), indent=1)
