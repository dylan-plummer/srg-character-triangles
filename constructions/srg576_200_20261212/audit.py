"""Check the formulas and ranks without the generator's row reduction or sign tests."""
import construct as src
from itertools import combinations, product
from collections import Counter
from pathlib import Path

def anf(u):
    a,b,c,d = [(u >> j)&1 for j in range(4)]
    return [a,b,c,d,a*b,a*c,a*d,b*c,b*d,c*d]

def parity(h, u):
    return sum(v * (h>>i & 1) for i,v in enumerate(anf(u))) % 2

def pf(h):
    a,b,c,d,e,f = [(h>>j)&1 for j in range(4,10)]
    return (a*f + b*e + c*d) % 2

def difference(i,j):
    return ((j%3 - i%3)%3) + 3*((j//3 - i//3)%3)

def coefficients(i,j):
    d = difference(i,j)
    assert d
    return src.X[d-1], src.Y[d-1] ^ (192 * (i//3 == 2))

def rank(rows):
    w = set(rows) - {0}
    n = 0
    while w:
        p = min(w, key=lambda x:x&-x)
        bit = p&-p
        w = {(x^p if x & bit else x) for x in w} - {0}
        n += 1
    return n

def run():
    pairs = list(combinations(range(9),2))
    idx = {e:i for i,e in enumerate(pairs)}
    constraints = []
    planes = Counter()
    for u in range(1,16):
        part = {}
        for i in range(9):
            stars = {x:[] for x in product(range(2), repeat=2)}
            for j in range(9):
                if j != i:
                    s = tuple(parity(t,u) for t in coefficients(i,j))
                    stars[s].append(j)
            for a,b in stars.values():
                part[i,a] = b
                part[i,b] = a
        blocks = set()
        for i,j in pairs:
            k = part[i,j]
            assert k == part[j,i]
            blocks.add(tuple(sorted([i,j,k])))
        assert len(blocks) == 12
        planes[tuple(sorted(blocks))] += 1
        for block in sorted(blocks):
            h = [idx[e] for e in combinations(block,2)]
            assert sum(parity(src.SIGN[e],u) for e in h) % 2 == int(u==4)
            constraints.append(sum(v << (10*e+k) for e in h for k,v in enumerate(anf(u))))
    print(len(planes), "different planes, use counts", sorted(planes.values()))
    print(len(constraints), "triangle equations, rank", rank(constraints))
    assert rank(constraints) == 175
    dimensions = Counter()
    for e,(i,j) in enumerate(pairs):
        V = (*coefficients(i,j), *coefficients(j,i))
        W = {0}
        for x in V:
            W |= {z^(x>>4) for z in W}
        assert all(pf(src.SIGN[e] ^ (v<<4)) for v in W)
        dimensions[len(W).bit_length()-1] += 1
        constraints.extend(v << (10*e+4) for v in range(1,64)
                           if all((w&v).bit_count()%2 == 0 for w in W))
    print("All polar checks passed, dimensions", sorted(dimensions.items()))
    assert rank(constraints)==291
    directions = src.family()
    assert rank(directions) == 69
    assert all(not ((v&c).bit_count() % 2) for v in directions for c in constraints)
    for name, index in src.EXAMPLES.items():
        change = sum((src.SIGN[i]^v) << (10*i)
                     for i,v in enumerate(src.coefficients(index,directions)))
        assert all(not ((change&c).bit_count()%2) for c in constraints)
        graph = src.graph6(src.build(src.coefficients(index,directions)))
        assert graph == Path("srg576_200_" + name + ".g6").read_bytes()
    print("Generators independent, every homogeneous equation passed, all files reproduced")

if __name__ == "__main__":
    run()
