"""Block-type-free sweep over ALL open rows of the table (v <= 1300, both degrees).

Setting: Theorem 3.2 on n sites of size 2^m (n >= 3), Cayley graph Cay(F_2^m, D_i) at each site, arbitrary 0/1 blocks
between sites, provided every non-constant coupling has absolute value w = (r - s)/3 and the non-constant characters
form isolated points and triangles.
Counting: a block of degree delta has constant coupling delta and, by Parseval on the block
(2^m delta = delta^2 + e w^2), exactly e = delta (2^m - delta)/w^2 couplings. A triangle character has 2 couplings,
so site i has tri_i = sum_j e_ij / 2 triangle characters and iso_i = 2^m - 1 - tri_i isolated ones, and
k = |D_i| + sum_j delta_ij. Isolated characters have local eigenvalue r or s, triangle characters r - w or s + w.
Parseval for D_i: sum_{u != 0} lambda = -|D_i|, sum lambda^2 = 2^m |D_i| - |D_i|^2; all values = |D_i| mod 2.
Output: every (row, m, k0, tri, pattern) passing these tests -> stageG_candidates.json (CP-SAT in stageG2.py)."""
import csv, math, json
rows = []
for r in csv.reader(open(str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'data' / 'brouwer_table_snapshot_20261209.csv'))):
    try: rows.append((r[0],) + tuple(map(int, r[1:5])) + (r[5],))
    except Exception: pass
cands = []; nrows = 0
for st, v, k, l, mu, c in rows:
    if st != '?': continue
    Dd = (l - mu) ** 2 + 4 * (k - mu); sq = math.isqrt(Dd)
    if sq * sq != Dd: continue
    r, s = (l - mu + sq) // 2, (l - mu - sq) // 2
    if (r - s) % 3: continue
    w = (r - s) // 3
    for m in range(2, 11):
        N = 2 ** m
        if v % N or v // N < 3: continue
        n = v // N; nrows += 1
        deltas = [(d, d * (N - d) // (w * w)) for d in range(0, N + 1) if (d * (N - d)) % (w * w) == 0]
        Emax = 2 * (N - 1)
        reach = {(0, 0)}                       # (sum delta, E) over n-1 blocks
        for _ in range(n - 1):
            reach = {(a + d, b + e) for a, b in reach for d, e in deltas if a + d <= k and b + e <= Emax}
        for sd, E in sorted(reach):
            k0 = k - sd
            if not 0 <= k0 <= N - 1 or E % 2: continue
            tri = E // 2; iso = N - 1 - tri
            vals = [r, s, r - w, s + w]
            for a_r in range(iso + 1):
                for bm in range(tri + 1):
                    a_s, bp = iso - a_r, tri - bm
                    used = [x for x, cnt in zip(vals, (a_r, a_s, bm, bp)) if cnt]
                    if any((x - k0) % 2 or abs(x) > k0 for x in used): continue
                    if a_r * r + a_s * s + bm * (r - w) + bp * (s + w) != -k0: continue
                    if a_r * r * r + a_s * s * s + bm * (r - w) ** 2 + bp * (s + w) ** 2 != N * k0 - k0 * k0: continue
                    cands.append(dict(row=[v, k, l, mu], comment=c, m=m, n=n, w=w, r=r, s=s, k0=k0, tri=tri, iso=iso, a_r=a_r, bm=bm))
print('row/m combinations screened:', nrows, ' Parseval-feasible site types:', len(cands))
byrow = {}
for x in cands: byrow.setdefault((tuple(x['row']), x['m']), []).append(x)
for (row, m), xs in sorted(byrow.items()):
    print(f'srg{row} m={m} n={xs[0]["n"]} w={xs[0]["w"]}: {len(xs)} types  e.g. (k0,tri,a_r,b-)={[(x["k0"], x["tri"], x["a_r"], x["bm"]) for x in xs[:6]]}')
json.dump(cands, open('stageG_candidates.json', 'w'))
