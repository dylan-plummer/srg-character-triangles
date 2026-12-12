"""Exact number of site-translation classes in the top-bit families (Burnside).
A translation fixes a member only if its top bits are equal at all sites (otherwise some e changes). With all top bits 0
it is a 'low' translation a, acting by q += L(a) independently of the member; with all top bits 1 it acts by
q += L(a) + dvec (dvec = the d bits of the member on each entry). Hence, with D the space of attainable d-vectors
(projection of S to the d coordinates; it contains 0 since the d=0 slice is non-empty) and K = ker L,
   #classes = 2^-rho |P| (1 + |Im L cap D| / |D|),   rho = dim T - dim K,
which equals 2^(dim P - rho) + 2^(dim P_{d=0} - rho) exactly when Im L cap D = 0."""
import sys, numpy as np
sys.argv = [sys.argv[0], 'none']
exec(open('ranks.py').read().split("which = sys.argv[1]")[0])
def basis_kernel(eqs, nv):
    """Kernel of the GF(2) system eqs (ints over nv bits): returns list of ints."""
    piv = {}
    for v in eqs:
        for b, row in sorted(piv.items(), reverse=True):
            if v >> b & 1: v ^= row
        if v:
            hb = v.bit_length() - 1
            for b in list(piv):
                if piv[b] >> hb & 1: piv[b] ^= v
            piv[hb] = v
    free = [b for b in range(nv) if b not in piv]
    ker = []
    for f in free:
        x = 1 << f
        for b, row in piv.items():
            if (row & ~(1 << b)) >> f & 1: x |= 1 << b
        ker.append(x)
    return ker
def family(path, n, fixed_group):
    m, N, h = 6, 64, 32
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
                        ent[(i, j, u, v & 31)] = (int(B[u, v] < 0), v >> 5, int(np.sign(s1) != np.sign(B[u, v])))
    keys = sorted(ent); col = {k: t for t, k in enumerate(keys)}; E = len(keys)
    rows = {}
    for k in keys: rows.setdefault((k[0], k[1], ent[k][2]), []).append(k)
    skel = {}
    for tri in triangles(T, N, n):
        sites = sorted(x // N for x in tri)
        if len(set(sites)) < 3: continue
        byS = {x // N: x % N for x in tri}; i, j, k = sites
        kk = [(i, j, byS[i] & 31, byS[j] & 31), (i, k, byS[i] & 31, byS[k] & 31), (j, k, byS[j] & 31, byS[k] & 31)]
        if not all(x in col for x in kk): continue
        skel[tuple(kk)] = T[N*i + (byS[i] & 31), N*i + (byS[i] & 31)] != T[N*i + (byS[i] | h), N*i + (byS[i] | h)]
    Q = lambda k: 1 << col[k]; Dd = lambda k: 1 << (E + col[k])
    eqs = []
    for r in rows.values(): eqs += [sum(Q(k) for k in r), sum(Dd(k) for k in r)]
    for (a, b, c), mixed in skel.items():
        eqs.append(Dd(a) ^ Dd(b) ^ Dd(c))
        if mixed: eqs += [Dd(a), Dd(b), Dd(c), Q(a) ^ Q(b) ^ Q(c)]
        else: eqs.append(Q(a) ^ Q(b) ^ Q(c) ^ (Dd(a) if ent[c][2] else 0))
    ker = basis_kernel(eqs, 2 * E)
    Dproj = [x >> E for x in ker]                         # d-coordinates of the homogeneous solutions
    dimD = rank2(Dproj, E)
    # low translations: generators (no top bit); for 768/182 only those fixing the subspace blocks
    gens = []
    if not fixed_group:
        for i in range(n):
            for b in range(5): gens.append({i: 1 << b})
    else:
        for g in range(n // 3):
            for b in range(5): gens.append({3 * g + t: 1 << b for t in range(3)})
            for t in (1, 2):
                for z in (5, 10, 16): gens.append({3 * g + t: z})
    Lvecs = []
    for a in gens:
        vec = 0
        for c, (i, j, u, vb) in enumerate(keys):
            v = vb | (ent[(i, j, u, vb)][1] << 5)
            if (bin(u & a.get(i, 0)).count('1') + bin(v & a.get(j, 0)).count('1')) & 1: vec |= 1 << c
        Lvecs.append(vec)
    dimL = rank2(Lvecs, E); dimSum = rank2(Lvecs + Dproj, E)
    inter = dimL + dimD - dimSum
    print(f'{path.split("/")[-1]}: dim S {len(ker)}, dim D (attainable d-vectors) {dimD}, dim S_(d=0) {len(ker) - dimD}, '
          f'dim Im L {dimL}, dim(Im L cap D) {inter}', flush=True)
W2 = W
family(W2 + 'srg704_190_20261212/srg704_190_A.g6', 11, False)
family(W2 + 'srg768_182_20261212/srg768_182_A.g6', 12, True)
family(W2 + 'srg768_177_20261212/srg768_177_A.g6', 12, False)
family(W2 + 'srg768_177_20261212/srg768_177_B.g6', 12, False)
