"""Generate SRG(640,213,72,70) with an optional integer seed.

The vertex 64*i+x is x in the i-th site. A digit string ij in SITES
denotes the unordered pair of letters i,j. See construction.pdf.
"""
import argparse
from itertools import combinations
from pathlib import Path

N = 640
BITS = 203
SIZE = 144 << BITS
V = range(64)
D = tuple(v*m for m in (1,8,9) for v in range(1,8))
SITES = ("01","12","23","03","02","13","04","14","24","34")
EDGES = ((0,1),(0,2),(1,2))
EXAMPLES = {"A":0, "B":1, "C":SIZE-1, "D":0x6402137270}

# FULL contains four columns, one lift direction and a quadratic mask.
FULL = [(50, 43, 3, 7, 59, 12), (33, 34, 8, 16, 32, 1), (12, 20, 1, 2, 4, 1), (37, 38, 9, 18, 36, 1), (33, 11, 1, 6, 49, 2), (13, 25, 4, 3, 5, 2), (33, 11, 40, 24, 32, 2)]
LARGE = [((1, 7, 8), (0, 1, 2)), ((2, 8, 9), (0, 1, 3)), ((3, 6, 9), (4, 5, 5)), ((4, 6, 8), (0, 1, 3)), ((5, 7, 9), (4, 5, 6))]
SMALL = [
    ((0, 1, 4), [(3, 12, 21), (56, 12, 26), (56, 12, 26)], (7, 7, 1), ((9, 45, 30, 32), (37, 18, 16, 32), (1, 3, 57, 3))),
    ((0, 3, 5), [(1, 29, 47), (18, 41, 38), (24, 37, 51)], (7, 5, 3), ((6, 20, 21, 44), (20, 11, 3, 24), (5, 12, 53, 12))),
    ((0, 6, 7), [(5, 11, 39), (27, 44, 17), (27, 44, 61)], (7, 5, 3), ((2, 58, 39, 19), (4, 31, 39, 19), (2, 11, 53, 11))),
    ((1, 2, 5), [(54, 10, 31), (32, 21, 26), (18, 15, 38)], (7, 1, 7), ((5, 45, 11, 37), (17, 13, 2, 38), (18, 34, 50, 12))),
    ((2, 3, 4), [(8, 34, 52), (24, 14, 43), (54, 10, 31)], (7, 7, 1), ((39, 14, 2, 18), (2, 47, 11, 45), (32, 8, 17, 13))),
]
PETERSEN = [
    ((0, 2), 9, (23, 35, 52), (9, 54, 63), (16, 40, 56)),
    ((0, 8), 56, (8, 16, 24), (10, 19, 25), (11, 17, 26)),
    ((0, 9), 49, (7, 10, 13), (17, 1, 16), (51, 5, 54)),
    ((1, 3), 56, (15, 23, 24), (3, 54, 53), (4, 27, 31)),
    ((1, 6), 54, (9, 18, 27), (11, 37, 46), (19, 47, 60)),
    ((1, 9), 14, (6, 51, 53), (10, 2, 8), (43, 6, 45)),
    ((2, 6), 29, (6, 10, 12), (28, 36, 56), (31, 32, 63)),
    ((2, 7), 29, (5, 35, 38), (28, 36, 56), (31, 32, 63)),
    ((3, 7), 13, (20, 35, 55), (5, 40, 45), (6, 48, 54)),
    ((3, 8), 13, (19, 34, 49), (4, 32, 36), (5, 40, 45)),
    ((4, 5), 56, (15, 23, 24), (45, 56, 21), (32, 63, 31)),
    ((4, 7), 54, (9, 18, 27), (11, 37, 46), (19, 47, 60)),
    ((4, 9), 14, (6, 51, 53), (28, 36, 56), (31, 32, 63)),
    ((5, 6), 13, (20, 35, 55), (5, 40, 45), (6, 48, 54)),
    ((5, 8), 13, (19, 34, 49), (6, 48, 54), (7, 56, 63)),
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
    return linear(row[:4], z) ^ (row[4] * q4(row[5], z))


def q3(r, z):
    p, q, s = [z >> i & 1 for i in range(3)]
    return p*q*(r >> 2) ^ p*s*(r >> 1 & 1) ^ q*s*(r & 1)


def square(u, a, v, b, phase):
    """Phase is the constant and the two linear terms in the physical exponent."""
    g, l, r = [phase >> i & 1 for i in range(3)]
    return [(u ^ (a*i), v ^ (b*j), (-1)**(g ^ ((i ^ l) & (j ^ r))))
            for i in range(2) for j in range(2)]



def pf(m):
    return ((m & 1)*(m >> 5) ^ (m >> 1 & 1)*(m >> 4 & 1) ^
            (m >> 2 & 1)*(m >> 3 & 1))


def canonical_masks():
    # For edges between two labels with lift mask 2, toggling bit 1
    # preserves the Pfaffian test. Normalize that bit on the first two edges.
    choices = [m for m in range(64) if m & 2 == 0 and pf(m) and pf(m ^ 2)]
    out = [(f,g,1 ^ f ^ g) for f in choices for g in choices if 1 ^ f ^ g in choices]
    if len(out) != 12 or out[0] != (12,33,44):
        raise ValueError("Quadratic mask list")
    return out


CANON = canonical_masks()
WIDTH = (11,11,10,11,10)


def large_blocks(k, digit, index=0):
    sites, maps = LARGE[k]
    if WIDTH[k] == 11:
        f,g = ((26,22) if digit & 1 else (22,26))
        f ^= digit >> 1 & 1
        g ^= digit >> 2 & 1
        digit >>= 3
    else:
        f,g,_ = CANON[index]
        f ^= (digit & 1)*2
        g ^= (digit & 2)
        digit >>= 2
    x,y = digit & 15, digit >> 4 & 15
    for (i,j), m, w in zip(EDGES, (f,g,1^f^g), (3^x,y,x^y)):
        terms = [(large_label(maps[i],z), large_label(maps[j],z),
                  -(-1)**(q4(m,z) ^ dot(w,z))) for z in range(1,16)]
        yield sites[i], sites[j], 3, terms


def small_blocks(k, digit):
    sites, maps, radicals, args = SMALL[k]
    x, y = digit & 7, digit >> 3 & 7
    for e, (i,j) in enumerate(EDGES):
        r = radicals[e]
        w = (x,y,x^y)[e] ^ (6 if e==0 else 0)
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
    if not 0 <= seed < SIZE:
        raise ValueError("Seed outside the range [0, 144 * 2**203)")
    extra = seed >> BITS
    for k,n in enumerate(WIDTH):
        yield from large_blocks(k, seed & ((1 << n)-1), extra % 12)
        seed >>= n
        if n==10:
            extra //= 12
    for k in range(5):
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
    if len(seen)!=45 or any(r.bit_count()!=213 for r in rows):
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
        path = args.out / f"srg640_213_{name}.g6"
        path.write_bytes(graph6(construct(value)))
        print(path)
