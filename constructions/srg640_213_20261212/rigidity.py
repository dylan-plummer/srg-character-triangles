"""Finite checks for the isomorphism theorem. Python 3.10+ only.

Input is one graph6 file, with the 640 vertices in ten consecutive sites.
Uses only the graph6 reader from verify.py. No generator or sign tables.
"""
from itertools import combinations, permutations
from pathlib import Path
import sys
from verify import decode, require, indices


def rank(values):
    pivots = {}
    for v in values:
        while v:
            p = v.bit_length()
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def xor(values):
    r = 0
    for v in values:
        r ^= v
    return r


N = range(10)
V = range(64)
SITES = ('01','12','23','03','02','13','04','14','24','34')
MASK = (1 << 64)-1
DEG = [sum(1<<i for i in range(640) if (i%64).bit_count() == d) for d in range(7)]
LINEAR = [1<<i for i in range(6)]


def anf(rows):
    # Boolean subset transform in both arguments, with 640-bit rows.
    a = list(rows)
    for b in LINEAR:
        m = sum(1<<i for i in range(640) if i & b)
        for r in range(640):
            if r & b:
                a[r] ^= a[r ^ b]
        for r in range(640):
            a[r] ^= (a[r] << b) & m
    return a


def code_checks(rows):
    # A+I gives a cubic on each internal block.
    a = anf([r ^ (1 << i) for i,r in enumerate(rows)])
    rows = [r ^ (1 << i) for i,r in enumerate(rows)]
    for i,r in enumerate(a):
        require(r & sum(DEG[max(0,4-(i%64).bit_count()):]) == 0, "degree exceeds three")
    print("Boolean total degree at most 3 in each block")
    for d in (3,2):
        ranks = [rank(row & DEG[3-d] for j,row in enumerate(a)
                      if j//64 != deleted and (j%64).bit_count() == d) for deleted in N]
        print(f"Ranks for degrees ({d},{3-d}) after each site deletion", ranks)
        require(ranks == [10 if d==3 else 60]*10, "rank check")

    # Linear part on the target of a 2-flat sum, and all third differences.
    lines = [(u,v,u^v) for u,v in combinations(range(1,64),2) if v < u^v]
    require(len(lines)==651, "2-flat directions")
    planes = {tuple(sorted((u,v,w,t,u^t,v^t,w^t)))
              for u,v,w in lines for t in range(1,64) if t not in (u,v,w)}
    require(len(planes)==1395, "3-flat directions")
    signatures = []
    numbers = []
    for i in N:
        r = rows[i*64:(i+1)*64]
        good = [p for p in planes if xor(r[x] for x in p)==r[0]]
        require(set().union(*good) == set(range(1,64)), "3-flats fail to cover a direction")
        numbers.append(len(good))
        signatures.append({sum((((r[0]^r[u]^r[v]^r[w]) >> (64*j+b) ^
                                 (r[0]^r[u]^r[v]^r[w]) >> (64*j)) & 1) << (6*j+k)
                               for j in N for k,b in enumerate(LINEAR)) for u,v,w in lines})
    print("3-space counts with zero third difference", numbers)
    print("Number of different 2-flat signatures", list(map(len,signatures)))
    shared = {(i,j): signatures[i] & signatures[j] for i,j in combinations(N,2)
              if signatures[i] & signatures[j]}
    require({k:len(v) for k,v in shared.items()} ==
            {(1,4):1, **{e:2 for e in combinations(range(6,10),2)}}, "signature overlaps")
    print("Shared signature counts", {k:len(v) for k,v in shared.items()})
    for i,j in shared:
        require(any(set(SITES[i]).isdisjoint(SITES[k]) != set(SITES[j]).isdisjoint(SITES[k])
                    for k in (0,2,3,5)), "unresolved sites")
    print("Degree profiles to sites 0,2,3,5 separate every possible merger")


def local_maps(D):
    # The basis is grouped as (1,2), (4,8), (16,32). Its members lie in D.
    require(set(LINEAR) <= D, "basis outside D")

    def extend(f):
        if len(f)==64:
            yield f
            return
        for x in D:
            if x in f:
                continue
            larger = f+[y^x for y in f]
            if all((i in D)==(z in D) for i,z in enumerate(larger)):
                yield from extend(larger)
    yield from extend([0])


def transpose(f):
    return [sum(((u & f[b]).bit_count() % 2) << k
                for k,b in enumerate(LINEAR)) for u in V]


def support_checks(rows):
    # Walsh support from unnormalized character sums in each cross block.
    D = set(indices(rows[0] & MASK))
    require(len(D)==21, "internal degree")
    W = [[(-1)**((x & u).bit_count()) for x in V] for u in V]
    support = {}
    for i in N:
        own = rows[64*i:64*(i+1)]
        for x,row in enumerate(own):
            require((row >> (64*i) & MASK)==sum(1 << (x^d) for d in D), "local graph")
        for j in range(i+1,10):
            c = 2 if set(SITES[i]).isdisjoint(SITES[j]) else 3
            adj = [list(indices(r >> (64*j) & MASK)) for r in own]
            require(all(len(row)==8*c for row in adj), "quotient")
            pairs = set()
            for v in V:
                vec = [sum(W[v][y] for y in row) for row in adj]
                if not any(vec):
                    continue
                for u in V:
                    t = sum(w*r for w,r in zip(W[u],vec))
                    if t and (u or v):
                        require(u*v and abs(t)==512, "unexpected cross term")
                        pairs.add((u,v))
            require(len(pairs)==c*(8-c), "term count")
            support[i,j] = pairs
            support[j,i] = {(v,u) for u,v in pairs}
    print("Petersen quotient, internal Cayley graphs and Walsh magnitudes verified")
    maps = [transpose(f) for f in local_maps(D)]
    require(len(maps)==1008, "linear group")
    print("Local linear automorphisms",len(maps))
    # The transposes run through the same group as the inverse transposes.
    left = {e: {u for u,v in terms} for e,terms in support.items()}
    candidates = {}
    for p in permutations('01234'):
        s = tuple(SITES.index(''.join(sorted(p[int(t)] for t in site))) for site in SITES)
        if any(len(values)!=len(left[s[i],s[j]]) for (i,j),values in left.items()):
            continue
        choices = []
        for i in N:
            choices.append([f for f in maps if all(
                {f[u] for u in left[i,j]} == left[s[i],s[j]] for j in N if j!=i)])
        candidates[s] = choices
    alive = [(s,c) for s,c in candidates.items() if all(c)]
    print("Site permutations passing support sizes, then support projections",
          len(candidates),len(alive))
    require(len(candidates)==4 and len(alive)==1 and alive[0][0]==tuple(N), "site actions")
    choices = alive[0][1]
    print("Local options before testing paired labels", list(map(len,choices)))
    require(list(map(len,choices))==[1,1,1,1,1,1,1,1,4,1], "linear actions")
    for i in (8,):
        allowed = [f for f in choices[i]
                   if {(f[u],v) for u,v in support[i,1]}==support[i,1]]
        require(allowed==[list(V)], "extra linear map")
    print("Only identity linear parts preserve the paired labels")
    r = rank((u << (6*i)) ^ (v << (6*j)) for (i,j),pairs in support.items()
             if i<j for u,v in pairs)
    require(r==60, "nontrivial translation kernel")
    t = rank((u << (6*i)) ^ (v << (6*j)) for (i,j),pairs in support.items()
             if i<j for u,v in pairs if sum(x==u for x,y in pairs)==1)
    require(t==60, "nontrivial translation kernel on triangles")
    print("Rank of translation equations",r,"using triangle edges alone",t)
    print("PASS isomorphisms are exactly independent site translations acting on the family")


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("srg640_213_A.g6")
    data = decode(path.read_bytes())
    code_checks(data)
    support_checks(data)
