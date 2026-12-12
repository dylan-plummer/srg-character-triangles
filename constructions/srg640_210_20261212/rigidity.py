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
    a = anf(rows)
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
    require(shared == {(7,9):{0}}, "unexpected overlap")
    print("Only intersecting signature sets are 7 and 9, with intersection {0}")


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
    require(len(D)==18, "internal degree")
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
    require(not set(SITES[1]).isdisjoint(SITES[7]) and
            set(SITES[1]).isdisjoint(SITES[9]), "7 and 9 need distinct profiles")
    print("Petersen quotient, internal Cayley graphs and Walsh magnitudes verified")
    maps = [transpose(f) for f in local_maps(D)]
    require(len(maps)==2160, "linear group")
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
    require(len(candidates)==8 and len(alive)==1 and alive[0][0]==tuple(N), "site actions")
    choices = alive[0][1]
    print("Local options before testing paired labels", list(map(len,choices)))
    require(list(map(len,choices))==[1,1,1,1,1,1,1,2,1,2], "linear actions")
    for i in (7,9):
        allowed = [f for f in choices[i]
                   if {(f[u],v) for u,v in support[i,5]}==support[i,5]]
        require(allowed==[list(V)], "extra linear map")
    print("Only identity linear parts preserve the paired labels")
    r = rank((u << (6*i)) ^ (v << (6*j)) for (i,j),pairs in support.items()
             if i<j for u,v in pairs)
    require(r==60, "nontrivial translation kernel")
    t = rank((u << (6*i)) ^ (v << (6*j)) for (i,j),pairs in support.items()
             if i<j for u,v in pairs if sum(x==u for x,y in pairs)==1)
    require(t==60, "nontrivial translation kernel on triangles")
    print("Rank of translation equations",r,"using triangle edges alone",t)
    # Check the local data used in the nongeometry argument.
    lines = {(u,v,u^v) for u,v in combinations(sorted(D),2) if u^v in D and v < u^v}
    require(len(lines)==6 and set().union(*lines)==D, "local triangles")
    for i in (6,7,8,9):
        forced = set().union(*(left[i,j] for j in N if set(SITES[i]).isdisjoint(SITES[j])))
        for line in lines:
            require(any(all((u&d).bit_count()%2==0 for d in line) for u in forced),
                    "missing annihilator")
    for (i,j),labels in left.items():
        if set(SITES[i]).isdisjoint(SITES[j]):
            require(any(u^v in labels for u,v in combinations(labels,2)), "missing line")
    require(all(any(sum(x==u for x,y in terms)==2 and
                        sum(W[u][d] for d in D)==2
                        for (j,k),terms in support.items() if j==i for u,v in terms)
                for i in N), "missing positive square pair")
    print("PASS local data for the clique obstruction")
    print("PASS isomorphisms are exactly independent site translations acting on the family")


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("srg640_210_A.g6")
    data = decode(path.read_bytes())
    code_checks(data)
    support_checks(data)
