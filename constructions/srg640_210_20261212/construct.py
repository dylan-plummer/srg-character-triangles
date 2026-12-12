"""Generate SRG(640,210,66,70) with an optional 209-bit seed.

The vertex 64*i+x is x in the i-th site. A digit string ij in SITES
denotes the unordered pair of letters i,j. See construction.pdf.
"""
import argparse
from itertools import combinations
from pathlib import Path

N = 640
BITS = 209
V = range(64)
D = (1,2,3,4,8,12,16,32,48,21,42,63,27,45,54,30,39,57)
SITES = ("01","12","23","03","02","13","04","14","24","34")
EDGES = ((0,1),(0,2),(1,2))
EXAMPLES = {"A":0, "B":1, "C":(1<<BITS)-1, "D":0x6402106670}

# A full triangle lists three sites and the row of FULL for each.
LARGE = [((0,6,7),(0,2,2)), ((1,7,8),(0,3,2)),
         ((2,8,9),(1,3,2)), ((3,6,9),(1,3,3))]
FULL = [(1, 2, 8, 16, 30), (27, 24, 18, 20, 26), (1, 11, 5, 16, 43), (2, 7, 10, 32, 23)]
# Sites, three linear maps, three radicals, three square arguments.
SMALL = [
    ((0, 1, 4), [(53, 23, 51), (31, 62, 50), (38, 31, 11)], (7, 2, 6), ((41, 20, 5, 11), (32, 25, 41, 2), (35, 4, 29, 35))),
    ((0, 3, 5), [(31, 62, 50), (38, 31, 56), (25, 41, 56)], (7, 6, 2), ((5, 11, 55, 10), (35, 4, 31, 36), (36, 21, 53, 8))),
    ((1, 2, 5), [(53, 23, 51), (37, 43, 15), (26, 38, 16)], (2, 7, 6), ((32, 25, 26, 7), (41, 20, 18, 35), (25, 6, 15, 20))),
    ((2, 3, 4), [(19, 33, 48), (40, 2, 34), (40, 16, 24)], (7, 6, 1), ((44, 20, 41, 2), (38, 9, 19, 55), (23, 13, 13, 24))),
    ((4, 6, 8), [(7, 2, 4), (19, 35, 63), (15, 35, 48)], (7, 6, 1), ((22, 44, 3, 53), (10, 43, 41, 7), (41, 7, 3, 53))),
    ((5, 7, 9), [(6, 1, 4), (28, 35, 44), (28, 35, 48)], (7, 6, 1), ((21, 61, 26, 5), (32, 18, 26, 5), (37, 10, 51, 10))),
]
# Directed site pair, common direction, three lists of base labels.
PETERSEN = [
    ((0, 2), 1, (10, 48, 58), (22, 41, 63), (23, 53, 34)),
    ((0, 8), 2, (28, 40, 52), (26, 47, 53), (29, 38, 59)),
    ((0, 9), 3, (25, 37, 60), (3, 54, 53), (6, 60, 58)),
    ((1, 3), 3, (25, 37, 60), (17, 52, 37), (28, 51, 47)),
    ((1, 6), 1, (10, 48, 58), (25, 31, 6), (55, 62, 9)),
    ((1, 9), 2, (28, 40, 52), (22, 43, 61), (25, 46, 55)),
    ((2, 6), 20, (10, 39, 45), (26, 47, 53), (29, 38, 59)),
    ((2, 7), 20, (8, 32, 40), (22, 43, 61), (25, 46, 55)),
    ((3, 7), 35, (15, 22, 25), (53, 3, 54), (58, 6, 60)),
    ((3, 8), 35, (14, 19, 29), (25, 31, 6), (55, 62, 9)),
    ((5, 4), 44, (11, 19, 24), (25, 46, 55), (26, 47, 53)),
    ((4, 7), 45, (15, 17, 30), (23, 41, 62), (29, 38, 59)),
    ((4, 9), 45, (14, 18, 28), (23, 41, 62), (29, 38, 59)),
    ((5, 6), 1, (12, 34, 46), (22, 37, 51), (23, 43, 60)),
    ((5, 8), 45, (9, 23, 30), (22, 51, 37), (23, 60, 43)),
]


def dot(x, y):
    return (x & y).bit_count() & 1


def linear(cols, z):
    x = 0
    for i, u in enumerate(cols):
        if z >> i & 1:
            x ^= u
    return x


def q4(m, z):
    pairs = combinations(range(4), 2)
    return sum((m >> k & z >> i & z >> j & 1)
               for k, (i, j) in enumerate(pairs)) & 1


def large_label(h, z):
    row = FULL[h]
    return linear(row[:4], z) ^ (row[4] * q4(12 if h < 2 else 1, z))


def q3(r, z):
    p, q, s = [z >> i & 1 for i in range(3)]
    return p*q*(r >> 2) ^ p*s*(r >> 1 & 1) ^ q*s*(r & 1)


def square(u, a, v, b, phase):
    """Phase is the constant and the two linear terms in the physical exponent."""
    g, l, r = [phase >> i & 1 for i in range(3)]
    return [(u ^ (a*i), v ^ (b*j), (-1)**(g ^ ((i ^ l) & (j ^ r))))
            for i in range(2) for j in range(2)]


def large_blocks(k, digit):
    sites, maps = LARGE[k]
    # Two independent pq terms and a choice of order for 26 and 22.
    f, g = ((22,26) if digit & 1 else (26,22))
    f ^= digit >> 1 & 1
    g ^= digit >> 2 & 1
    x, y = digit >> 3 & 15, digit >> 7 & 15
    for (i,j), m, w in zip(EDGES, (f,g,f^g), (x,y,x^y)):
        terms = [(large_label(maps[i],z), large_label(maps[j],z),
                  -(-1)**(q4(m,z) ^ dot(w,z))) for z in range(1,16)]
        yield sites[i], sites[j], 3, terms


def small_blocks(k, digit):
    sites, maps, radicals, args = SMALL[k]
    x, y = digit & 7, digit >> 3 & 7
    for e, (i,j) in enumerate(EDGES):
        r = radicals[e]
        w = (x,y,x^y)[e] ^ (3 if k<3 and e==0 else 0)
        terms = [(linear(maps[i],z), linear(maps[j],z),
                  -(-1)**(q3(r,z) ^ dot(w,z))) for z in range(1,8)]
        u,a,v,b = args[e]
        d = digit >> (6+3*e) & 7
        terms.extend(square(u,a,v,b,d))
        terms.extend(square(u ^ linear(maps[i],r), a, v ^ linear(maps[j],r), b,
                            d ^ 1 ^ q3(r,r) ^ dot(w,r)))
        yield sites[i], sites[j], 3, terms


def petersen_block(k, digit):
    (i,j), a, U, X, Y = PETERSEN[k]
    # Two even-parity bit triples and a constant triple.
    s, t = digit & 3, digit >> 2 & 3
    phases = (s, t, s ^ t)
    terms = []
    for u,x,y,d in zip(U,X,Y,phases):
        terms.extend(square(u,a,x,x^y,d | (digit >> 4 << 2)))
    return i, j, 2, terms


def blocks(seed=0):
    """Yield source site, target site, constant and signed Walsh terms."""
    if not 0 <= seed < (1 << BITS):
        raise ValueError("Seed must be a nonnegative 209-bit integer")
    for k in range(4):
        yield from large_blocks(k, seed & 2047)
        seed >>= 11
    for k in range(6):
        yield from small_blocks(k, seed & 32767)
        seed >>= 15
    for k in range(15):
        yield petersen_block(k, seed & 31)
        seed >>= 5


def construct(seed=0):
    chi = [[1-2*dot(u,x) for x in V] for u in V]
    rows = [0]*N
    for i in range(N):
        for d in D:
            rows[i] |= 1 << (i^d)
    seen = set()
    for i,j,c,terms in blocks(seed):
        key = min(i,j),max(i,j)
        if i == j or key in seen:
            raise ValueError("Invalid site pair")
        seen.add(key)
        for x in V:
            values = [c]*64
            for u,v,h in terms:
                s = h*chi[u][x]
                values = [r+s*t for r,t in zip(values,chi[v])]
            for y,w in enumerate(values):
                if w == 8:
                    rows[64*i+x] |= 1 << (64*j+y)
                    rows[64*j+y] |= 1 << (64*i+x)
                elif w != 0:
                    raise ValueError((i,j,x,y,w))
    if len(seen)!=45 or any(r.bit_count()!=210 for r in rows):
        raise ValueError("Invalid degrees")
    return rows


def graph6(rows):
    data = bytearray([126,63,63+N//64,63+N%64])
    h = i = 0
    for v in range(N):
        for u in range(v):
            h = 2*h + (rows[v]>>u & 1)
            i += 1
            if i == 6:
                data.append(h+63)
                h = i = 0
    if i:
        data.append((h<<(6-i))+63)
    return bytes(data)+b'\n'


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed",type=lambda s:int(s,0))
    p.add_argument("--out",type=Path,default=Path("."))
    args = p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    seeds = EXAMPLES if args.seed is None else {f"{args.seed:x}":args.seed}
    for name,value in seeds.items():
        path = args.out / f"srg640_210_{name}.g6"
        path.write_bytes(graph6(construct(value)))
        print(path)
