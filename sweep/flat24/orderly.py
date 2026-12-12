"""Complete classification of A-sets in F_2^6 (coupling sets of degree-24, w=8 flat blocks on 64-point sites).
A-set: 15 non-zero points A with signs eps such that S(x) = sum_a eps_a (-1)^{a.x} takes only the values 5 and -3
(equivalently g = (3+S)/8 is 0/1 with Fourier coefficients +-1/8 exactly on A).
Method: orderly generation of all t-subsets of PG(5,2) up to GL(6,2), t = 1..15 (canonical form of the point-line
incidence graph with the subset colored; igraph convention perm[position] = vertex, verified in ../t288/skew.py);
then the parity filter (S^2 = 2S+15 forces: every point of A on an odd number of lines inside A, every other point on an
even number of lines with exactly two points in A), then an exhaustive check of all 2^15 sign vectors (up to global
sign) with numpy."""
import itertools, json, sys, numpy as np, igraph as ig
from multiprocessing import Pool
N = 64; pts = list(range(1, N))
lines = sorted({frozenset({a, b, a ^ b}) for a in pts for b in pts if a < b}, key=sorted); L = len(lines)
E = [(p - 1, 63 + i) for i, l in enumerate(lines) for p in l]
base = ig.Graph(n=63 + L, edges=E)
def canon(sel):
    """Full canonical key (graph + coloring) -- position-only keys are NOT invariant (tested)."""
    col = [0] * 63 + [1] * L
    for a in sel: col[a - 1] = 2
    perm = base.canonical_permutation(color=col)
    pos = [0] * len(perm)
    for i, v in enumerate(perm): pos[v] = i
    newcol = [0] * len(pos)
    for v, c in enumerate(col): newcol[pos[v]] = c
    return hash((tuple(sorted(tuple(sorted((pos[a], pos[b]))) for a, b in E)), tuple(newcol)))
def extend(sel):
    out = {}
    for a in pts:
        if a in sel: continue
        ns = tuple(sorted(sel + (a,)))
        key = canon(ns)
        if key not in out: out[key] = ns
    return out
if __name__ == '__main__':
    # sanity: two equivalent 2-sets must get the same key, two inequivalent 3-sets (line vs triangle) different keys
    assert canon((1, 2)) == canon((5, 40)); assert canon((1, 2, 3)) != canon((1, 2, 4)); assert canon((1, 2, 3)) == canon((7, 9, 14)); assert canon((1, 2, 4, 8)) == canon((3, 5, 9, 17))
    level = {canon((1,)): (1,)}
    with Pool(6) as pool:
        for t in range(2, 16):
            nxt = {}
            for d in pool.map(extend, list(level.values()), chunksize=8):
                for k_, v in d.items(): nxt.setdefault(k_, v)
            level = nxt; print('t', t, 'classes', len(level), flush=True)
    json.dump(list(level.values()), open('subsets15.json', 'w'))
    X = np.array([[1 if bin(a & x).count('1') % 2 == 0 else -1 for x in range(N)] for a in range(N)])
    signs = np.array(list(itertools.product((1, -1), repeat=14)))
    signs = np.hstack([np.ones((len(signs), 1), int), signs])
    out = []
    for A in level.values():
        Aset = set(A)
        ok = True
        for c in pts:
            n_c = sum(1 for a in A if (a ^ c) in Aset and a < (a ^ c))
            if (n_c % 2) != (1 if c in Aset else 0): ok = False; break
        if not ok: continue
        S = signs @ X[list(A)]                              # (2^14, 64)
        good = np.all((S == 5) | (S == -3), axis=1)
        if good.any():
            span = {0}
            for a in A: span |= {x ^ a for x in span}
            nl = sum(1 for l in lines if l <= Aset)
            out.append(dict(A=list(A), dim=int(np.log2(len(span))), internal_lines=nl, sign_vectors=int(good.sum())))
            print('A-set', out[-1], flush=True)
    print('A-set classes in F_2^6:', len(out), ' by span dimension:', {d: sum(o['dim'] == d for o in out) for d in (4, 5, 6)})
    json.dump(out, open('asets_F2_6.json', 'w'), indent=1)
