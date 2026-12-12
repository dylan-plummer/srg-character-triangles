"""Stage A of the independent Table-4 sweep: arithmetic of the row template.

Template (covers all three known constructions):
  n sites F_2^m, w = 2^(m-3); every site i has a Cayley graph Cay(F_2^m, D), |D| = k0;
  site pairs joined by 0, 1 or 2 rows (2 rows = opposite e). S = row-multiplicity matrix, Q = k0 I + w S.
  sigma = number of single-row partners of a site (0 or 2; single rows form disjoint triangles, so that the
  label-h characters form isolated points or triangles); delta = number of double-row partners; rho = sigma + 2 delta.
  Each row has 3 entries at each of its sites, each used low label carries 2 entry ends -> 3 rho/2 used low labels,
  3 rho triangle characters from entries, plus h if sigma = 2.
Conditions checked:
  (1) rho even, 3 rho/2 <= 2^(m-1) - 1, k0 = k - w rho in [0, 2^m - 1];
  (2) S has nontrivial eigenvalues among theta_r = (r-k0)/w, theta_s = (s-k0)/w (integers), multiplicities q_r + q_s = n-1,
      tr S = 0, tr S^2 = n (sigma + 4 delta);
  (3) sigma = 0 forces S = 2(J - I) (a graph with two nontrivial eigenvalues differing by 3/2 does not exist),
      so delta = n - 1; sigma = 2 needs 3 | n;
  (4) Parseval per site: sum_{u!=0} lambda = -k0, sum lambda^2 = 2^m k0 - k0^2, with lambda in {r,s} on the
      iso = 2^m - 1 - tri isolated characters and in {r-w, s+w} on the tri characters (counts a_r, b_minus);
  (5) global multiplicity of r: q_r + sum_i (a_r + (2 b_minus + b_plus)/3) = f_r, with sum_i b_minus, b_plus = 0 mod 3.
"""
import csv, math, itertools, json, sys
rows = []
for r in csv.reader(open(str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'data' / 'brouwer_table_snapshot_20261209.csv'))):
    try: rows.append((r[0],) + tuple(map(int, r[1:5])) + (r[5],))
    except Exception: pass
targets = []
for st, v, k, l, mu, c in rows:
    if st != '?': continue
    D = (l - mu) ** 2 + 4 * (k - mu); sq = math.isqrt(D)
    if sq * sq != D: continue
    r, s = (l - mu + sq) // 2, (l - mu - sq) // 2
    for m in range(4, 10):
        w = 2 ** (m - 3)
        if v % 2 ** m == 0 and r - s == 3 * w and v // 2 ** m >= 3:
            f_r = (-k - (v - 1) * s) // (r - s)
            targets.append(dict(v=v, k=k, lam=l, mu=mu, r=r, s=s, m=m, n=v // 2 ** m, w=w, f_r=f_r, comment=c))
out = []
for T in targets:
    m, n, w, k, r, s = T['m'], T['n'], T['w'], T['k'], T['r'], T['s']
    N = 2 ** m; L = N // 2 - 1
    surv = []
    for sigma in (0, 2):
        if sigma == 2 and n % 3: continue
        for rho in range(sigma, 2 * L + 1, 2):
            if 3 * rho // 2 > L or (rho - sigma) % 2: continue
            delta = (rho - sigma) // 2
            if sigma + delta > n - 1: continue
            if sigma == 0 and delta != n - 1: continue
            k0 = k - w * rho
            if not 0 <= k0 <= N - 1: continue
            # quotient spectrum
            qs = []
            for qr in range(n):
                qs_ = n - 1 - qr
                th_r, th_s = (r - k0) / w, (s - k0) / w
                if qr and th_r != int(th_r): continue
                if qs_ and th_s != int(th_s): continue
                tr1 = rho + qr * th_r + qs_ * th_s
                tr2 = rho ** 2 + qr * th_r ** 2 + qs_ * th_s ** 2
                if tr1 == 0 and tr2 == n * (sigma + 4 * delta): qs.append((qr, qs_))
            if not qs: continue
            tri = 3 * rho + (1 if sigma == 2 else 0); iso = N - 1 - tri
            pats = []
            for a_r in range(iso + 1):
                a_s = iso - a_r
                for bm in range(tri + 1):
                    bp = tri - bm
                    S1 = a_r * r + a_s * s + bm * (r - w) + bp * (s + w)
                    S2 = a_r * r * r + a_s * s * s + bm * (r - w) ** 2 + bp * (s + w) ** 2
                    if S1 == -k0 and S2 == N * k0 - k0 * k0: pats.append((a_r, bm))
            if not pats: continue
            # global multiplicity with sites allowed to differ: need multiset of n patterns
            for qr, qs_ in qs:
                need = T['f_r'] - qr   # = sum_i (a_r + (2 bm + bp)/3)
                # contribution per site times 3: 3 a_r + 2 bm + bp ; need 3*need total
                contrib = sorted({3 * a + 2 * b + (tri - b) for a, b in pats})
                # reachable sums of n contributions (small DP)
                reach = {0}
                for _ in range(n):
                    reach = {x + c for x in reach for c in contrib if x + c <= 3 * need}
                if 3 * need in reach:
                    surv.append(dict(sigma=sigma, rho=rho, delta=delta, k0=k0, q_r=qr, q_s=qs_, theta_r=(r - k0) / w,
                                     theta_s=(s - k0) / w, tri=tri, iso=iso, patterns=pats, need3=3 * need))
    T['stageA'] = surv; out.append(T)
    tag = 'realized' if (T['v'], T['k']) in {(768, 182), (768, 177), (704, 190), (768, 585), (768, 590), (704, 513)} else ''
    print(f"m={m} n={n:2d} srg({T['v']},{T['k']},{T['lam']},{T['mu']}) r={r} s={s}: {len(surv)} stage-A cases {tag}")
    for c in surv: print('    sigma=%d rho=%d k0=%d q=(%d,%d) theta=(%g,%g) patterns(a_r,b-)=%s' % (c['sigma'], c['rho'], c['k0'], c['q_r'], c['q_s'], c['theta_r'], c['theta_s'], c['patterns']))
json.dump(out, open('stageA.json', 'w'), indent=1)
