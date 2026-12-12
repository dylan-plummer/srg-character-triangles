"""Quadratic construction for srg(576,200,64,72). Python 3.10+, standard library."""
from argparse import ArgumentParser
from functools import reduce
from itertools import combinations, product
from operator import xor
from pathlib import Path

SITES = range(9)
EDGES = tuple(combinations(SITES, 2))
U = range(1, 16)
MONOMIALS = (1, 2, 4, 8, 3, 5, 9, 6, 10, 12)
X = (199, 199, 12, 1, 10, 14, 9, 0)
Y = (13, 205, 456, 226, 295, 267, 486, 32)
SIGN = (
    848, 864, 656, 656, 912, 656, 192, 192,
    660, 912, 657, 670, 198, 593, 705,
    665, 927, 662, 717, 562, 661,
    925, 592, 660, 973, 788,
    937, 791, 596, 294,
    460, 228, 663,
    917, 668,
    877,
)
EXAMPLES = {"A": 0, "B": 0x576200, "C": (1 << 69) - 1, "D": 42}

def dot(a, b):
    return (a & b).bit_count() % 2

def feature(u):
    return sum(1 << j for j, mask in enumerate(MONOMIALS) if u & mask == mask)

def label(i, j):
    """Two extra bits, in coefficient form. Sites numbered by x + 3y."""
    d = (j - i) % 3 + 3 * ((j // 3 - i // 3) % 3)
    assert d
    return X[d - 1], Y[d - 1] ^ (192 if i >= 6 else 0)

def extra(i, j, u):
    a, b = label(i, j)
    return dot(feature(u), a) + 2 * dot(feature(u), b)

def triangles(u):
    return [(i, j, k) for i, j, k in combinations(SITES, 3)
            if extra(i, j, u) == extra(i, k, u)
            and extra(j, i, u) == extra(j, k, u)
            and extra(k, i, u) == extra(k, j, u)]

def check(signs):
    """Finite geometric checks of the spectral proof."""
    assert len(signs) == 36
    for u in U:
        for i in SITES:
            assert sorted(extra(i, j, u) for j in SITES if i != j) == [0,0,1,1,2,2,3,3]
        lines = triangles(u)
        assert sorted(e for t in lines for e in combinations(t, 2)) == list(EDGES)
        for t in lines:
            masks = [signs[EDGES.index(e)] for e in combinations(t, 2)]
            assert dot(feature(u), reduce(xor, masks)) == (u == 4)

def nullspace(rows, n):
    pivots = {}
    for r in rows:
        while r:
            i = r.bit_length() - 1
            if i not in pivots:
                pivots[i] = r
                break
            r ^= pivots[i]
    for f in range(n):
        if f not in pivots:
            x = 1 << f
            for i in sorted(pivots):
                x |= dot(pivots[i], x) << i
            yield x

def family():
    """Independent changes to the 360 coefficients that preserve both tests."""
    rows = [sum(feature(u) << (10 * EDGES.index(e)) for e in combinations(t, 2))
            for u in U for t in triangles(u)]
    assert len(rows) == 180
    print("Triangle equation rank", 360 - len(list(nullspace(rows, 360))))
    for k, (i, j) in enumerate(EDGES):
        basis = [a >> 4 for a in (*label(i, j), *label(j, i))]
        rows.extend(v << (10 * k + 4) for v in nullspace(basis, 6))
    directions = list(nullspace(rows, 360))
    print("Combined rank", 360 - len(directions), "dimension", len(directions))
    assert len(directions) == 69
    return directions

def coefficients(index, directions):
    if not 0 <= index < 1 << len(directions):
        raise ValueError("Index must be a nonnegative integer below 2^69")
    diff = reduce(xor, (v for i, v in enumerate(directions) if index >> i & 1), 0)
    return [a ^ ((diff >> (10*k)) & 1023) for k, a in enumerate(SIGN)]

def build(signs=SIGN):
    check(signs)
    adj = [bytearray(576) for _ in range(576)]
    for x in range(576):
        for d in (4, 5, 6, 7, 12, 13, 14, 15):
            adj[x][x ^ d] = 1
    for (i, j), q in zip(EDGES, signs, strict=True):
        a, b = label(i, j)
        c, d = label(j, i)
        for r, s in product(range(4), repeat=2):
            h = q ^ (a if r & 1 else 0) ^ (b if r & 2 else 0)
            h ^= (c if s & 1 else 0) ^ (d if s & 2 else 0)
            walsh = [sum((-1)**(dot(feature(u), h) ^ dot(z, u)) for u in range(16))
                     for z in range(16)]
            assert set(walsh) == {-4, 4}
            for x, y in product(range(16), repeat=2):
                if walsh[x ^ y] == -4:
                    l, m = 64*i + 16*r + x, 64*j + 16*s + y
                    adj[l][m] = adj[m][l] = 1
    return adj

def graph6(adj):
    assert len(adj) == 576
    data = bytearray(b'~?H?')
    t = 0
    for j in range(576):
        for i in range(j):
            t = 2*t + adj[i][j]
            if (j*(j-1)//2+i+1) % 6 == 0:
                data.append(63+t)
                t = 0
    assert len(data) == 27604
    return bytes(data) + b'\n'

if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("."))
    ap.add_argument("--index", type=lambda s: int(s, 0))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    directions = family()
    examples = EXAMPLES if args.index is None else {str(args.index): args.index}
    for name, index in examples.items():
        dest = args.out / ("srg576_200_" + name + ".g6")
        dest.write_bytes(graph6(build(coefficients(index, directions))))
        print(dest, "index", index)
