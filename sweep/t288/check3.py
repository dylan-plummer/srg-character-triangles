"""Independent check of the 288 obstruction without reduction modulo Aut(C): site 0 has a fixed labeling, sites 1 and
2 range over all 8! bijections; count triples (sigma_0, sigma_1, sigma_2) with all three pairs Fano-consistent.
Fano structures recomputed here directly from the plane coordinates (not from setup288's table)."""
import json, itertools
S = json.load(open('setup288.json'))
C = [frozenset(P) for P in S['planes']]
def pt(a, b): (p,) = tuple(C[a] & C[b]); return p
V = range(9)
def fano(i, sig, j):          # sig: dict site -> plane
    a = sig[j]; inv = {sig[k]: k for k in sig}
    out = set()
    for b, c in itertools.combinations([x for x in range(8) if x != a], 2):
        p = pt(a, b) ^ pt(a, c)
        d = next(x for x in range(8) if x not in (a, b, c) and pt(a, x) == p)
        out.add(frozenset({inv[b], inv[c], inv[d]}))
    return frozenset(out)
s0 = {k: k - 1 for k in range(1, 9)}
ok1 = []
for p in itertools.permutations(range(8)):
    s1 = dict(zip([0, 2, 3, 4, 5, 6, 7, 8], p))
    if fano(1, s1, 0) == fano(0, s0, 1): ok1.append(s1)
print('site-1 labelings consistent with site 0 (out of 40320):', len(ok1), flush=True)
n2 = 0
for p in itertools.permutations(range(8)):
    s2 = dict(zip([0, 1, 3, 4, 5, 6, 7, 8], p))
    if fano(2, s2, 0) != fano(0, s0, 2): continue
    for s1 in ok1:
        if fano(2, s2, 1) == fano(1, s1, 2): n2 += 1
print('consistent (sigma_1, sigma_2) pairs:', n2)
