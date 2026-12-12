"""Classification of flat 12-sets in F_2^6 (coupling sets of degree-16, w=8 flat blocks on 64-point sites, and of the
local sets D u {0} of NL_7(24) sites). Flat 12-set: 12 non-zero points A with signs eps such that
S(x) = sum_a eps_a (-1)^{a.x} takes only the values 6 and -2 (so g = (2+S)/8 is 0/1 with density 1/4).
S^2 = 4S + 12 forces: every point of A on an even number (>= 2) of lines inside A, every other non-zero point on an
even number of lines with its two other points in A. Orderly generation as in ../flat24/orderly.py (same canonical key)."""
import itertools, json, sys, numpy as np
sys.path.insert(0, '../flat24'); from orderly import canon, extend, pts
from multiprocessing import Pool
T = 12
def parity_ok(A):
    S = set(A)
    for c in range(1, 64):
        n = sum(1 for a in A if (a ^ c) in S and a != c and a < (a ^ c)) if c in S else sum(1 for a in A if (a ^ c) in S and a < (a ^ c))
        if n % 2 or (c in S and n == 0): return False
    return True
if __name__ == '__main__':
    level = {canon((1,)): (1,)}
    with Pool(7) as pool:
        for t in range(2, T + 1):
            nxt = {}
            for d in pool.map(extend, list(level.values()), chunksize=8):
                for k_, v in d.items(): nxt.setdefault(k_, v)
            level = nxt; print('t', t, 'classes', len(level), flush=True)
    cand = [A for A in level.values() if parity_ok(A)]; print('parity filter:', len(cand), flush=True)
    X = np.array([[1 if bin(a & x).count('1') % 2 == 0 else -1 for x in range(64)] for a in range(64)])
    signs = np.array(list(itertools.product((1, -1), repeat=T)))
    out = []
    for A in cand:
        S = signs @ X[list(A)]
        ok = np.all((S == 6) | (S == -2), axis=1)
        if ok.any():
            span = np.linalg.matrix_rank(np.array([[(a >> i) & 1 for i in range(6)] for a in A]))  # real rank: only a hint
            r2 = 0; basis = []
            for a in A:
                for b in basis: a = min(a, a ^ b)
                if a: basis.append(a)
            nl = sum(1 for a, b in itertools.combinations(A, 2) if (a ^ b) in A and a < b < (a ^ b)) if False else len({frozenset({a, b, a ^ b}) for a in A for b in A if a != b and (a ^ b) in A})
            out.append({'A': list(A), 'dim': len(basis), 'lines': nl, 'nsigns': int(ok.sum()), 'signs': signs[ok].tolist()})
            print('flat 12-set', A, 'dim', len(basis), 'lines', nl, 'valid sign vectors', int(ok.sum()), flush=True)
    json.dump(out, open('flat12_F2_6.json', 'w'))
    print('total', len(out))
