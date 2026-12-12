"""For the live n=9, m=6 targets (and 448, 288, 960/137): list every multiset of block degrees at a site that is
compatible with a locally feasible site type (k0, tri, a_r, b-) and with block parity. Allowed degrees delta: e(delta)
= delta(64-delta)/64 integer and some nu in [0,e] with delta + 8(e - 2 nu) in {0,64}."""
import json, itertools, math
loc = json.load(open('stageG_m56_local.json'))
targets = [(576, 150), (576, 200), (576, 225), (576, 250), (448, 162), (960, 137), (288, 41), (288, 42)]
for v, k in targets:
    cs = [c for c in loc if tuple(c['row'][:2]) == (v, k) and c['local'] != 'INFEASIBLE']
    if not cs: print(v, k, 'no types'); continue
    m, n, w = cs[0]['m'], cs[0]['n'], cs[0]['w']; N = 2 ** m
    allowed = []
    for d in range(0, N + 1):
        if (d * (N - d)) % (w * w): continue
        e = d * (N - d) // (w * w)
        nus = [nu for nu in range(e + 1) if d + w * (e - 2 * nu) in (0, N)]
        if nus: allowed.append((d, e, sorted({x % 2 for x in nus})))
    print(f'srg({v},{k}) m={m} n={n} w={w}: allowed (delta, e, nu parity) = {allowed}')
    seen = set()
    for c in cs:
        for combo in itertools.combinations_with_replacement(allowed, n - 1):
            if sum(d for d, _, _ in combo) != k - c['k0'] or sum(e for _, e, _ in combo) != 2 * c['tri']: continue
            key = (c['k0'], c['tri'], c['a_r'], c['bm'], tuple(d for d, _, _ in combo))
            if key in seen: continue
            seen.add(key)
            print(f'   k0={c["k0"]} tri={c["tri"]} a_r={c["a_r"]} b-={c["bm"]} local={c["local"]}  degrees={[d for d, _, _ in combo]}')
