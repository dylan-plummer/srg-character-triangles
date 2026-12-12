"""Site translations inside the families (audit item A2).
Translating site i by a_i is a graph isomorphism. On the parameters it acts by
  q(entry i<j) += ubar.a_i + v.a_j   (v = vbar + d h),   e(row i<j) += t(a_i) + t(a_j),   d unchanged
(top-bit families; for 672 only q, with v the label at j). The parameter space P = S x (site moves) has dimension
dim S + (n-1) for top-bit families and dim S for 672. Its translation classes number 2^(dim P - rank), where rank is
the F_2-rank of the translation action (restricted, for 768/182, to translations fixing the within-group subspace
blocks, i.e. a_i + a_j in U for sites of one group). This is an upper bound for the number of isomorphism classes."""
import sys, itertools, numpy as np
sys.argv = [sys.argv[0], 'none']
exec(open('ranks.py').read().split("which = sys.argv[1]")[0])
def rank_rows(vecs):
    return rank2(vecs, None)
def topbit_translations(path, n, m, fixed_group=False):
    N, h = 2 ** m, 2 ** (m - 1)
    A = load(path); T = charmat(A, m)
    ent = {}
    for i in range(n):
        for j in range(i + 1, n):
            if fixed_group and i // 3 == j // 3: continue
            B = T[N*i:N*i+N, N*j:N*j+N]
            for u in range(1, h):
                for v in range(1, N):
                    if abs(B[u, v]) > 1e-9:
                        s1 = B[u ^ h, v ^ h]
                        ent[(i, j, u, v & (h - 1))] = (v >> (m - 1), int(np.sign(s1) != np.sign(B[u, v])))
    keys = sorted(ent); E = len(keys)
    rows = sorted({(k[0], k[1], ent[k][1]) for k in keys}); R = len(rows); ridx = {r: t for t, r in enumerate(rows)}
    # generators of the translation group: unit vectors a_i = e_b (bit b at site i); for 182 restricted subgroup
    gens = []
    if not fixed_group:
        for i in range(n):
            for b in range(m): gens.append({i: 1 << b})
    else:
        U = [z for z in range(N) if (z & 3) == ((z >> 2) & 3) and not (z >> 5)]          # U = {z0=z2, z1=z3, z5=0}
        Ub = [z for z in U if z in (5, 10, 16)]                                         # basis of U
        for g in range(n // 3):
            for b in range(m): gens.append({3 * g + t: 1 << b for t in range(3)})       # same vector on the whole group
            for t in (1, 2):
                for z in Ub: gens.append({3 * g + t: z})                                 # vary within the group by U
    vecs = []
    for a in gens:
        vec = 0
        for c, (i, j, u, vb) in enumerate(keys):
            d, e = ent[(i, j, u, vb)]
            v = vb | (d << (m - 1))
            bit = (bin(u & a.get(i, 0)).count('1') + bin(v & a.get(j, 0)).count('1')) & 1
            if bit: vec |= 1 << c
        for (i, j, e) in rows:
            bit = ((a.get(i, 0) >> (m - 1)) ^ (a.get(j, 0) >> (m - 1))) & 1
            if bit: vec |= 1 << (E + ridx[(i, j, e)])
        vecs.append(vec)
    return len(gens), rank2(vecs, E + R)
def plain_translations(path, n, m):
    N = 2 ** m; A = load(path); T = charmat(A, m)
    coup = []
    for i in range(n):
        for j in range(i + 1, n):
            B = T[N*i:N*i+N, N*j:N*j+N]
            for u in range(1, N):
                for v in range(1, N):
                    if abs(B[u, v]) > 1e-9: coup.append((i, j, u, v))
    vecs = []
    for i in range(n):
        for b in range(m):
            a = {i: 1 << b}; vec = 0
            for c, (p, q, u, v) in enumerate(coup):
                if (bin(u & a.get(p, 0)).count('1') + bin(v & a.get(q, 0)).count('1')) & 1: vec |= 1 << c
            vecs.append(vec)
    return n * m, rank2(vecs, len(coup))
for name, path, n, m, dimP, kind in [
        ('704/190', W + 'srg704_190_20261212/srg704_190_A.g6', 11, 6, 122 + 10, 'top'),
        ('768/182', W + 'srg768_182_20261212/srg768_182_A.g6', 12, 6, 169 + 11, 'top182'),
        ('768/177 A', W + 'srg768_177_20261212/srg768_177_A.g6', 12, 6, 146 + 11, 'top'),
        ('768/177 B', W + 'srg768_177_20261212/srg768_177_B.g6', 12, 6, 157 + 11, 'top'),
        ('672/183 A', W + 'srg672_183_20261212/srg672_183_A.g6', 21, 5, 232, 'plain')]:
    if kind == 'plain': g, r = plain_translations(path, n, m)
    else: g, r = topbit_translations(path, n, m, fixed_group=(kind == 'top182'))
    print(f'{name}: dim P = {dimP}, translation group dim {g}, rank of its action {r}, translation classes 2^{dimP - r}', flush=True)
