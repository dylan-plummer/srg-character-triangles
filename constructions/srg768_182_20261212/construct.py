"""Generate srg(768,182,46,42) from a 120-bit integer. Python 3.10+, no packages."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path

# A row gives i,j and six signed pairs. The first three have e=0 and
# the last three e=1. A minus on the first label denotes q=1.
TABLE = """
0  3   11 14   26 29   17 19     14 11   29 26   19 17
0  4    7 23   18  2   21 21     30  9   31 24    1 17
0  5   20 20    8 12   28 24     27 30   25 29    2  3
0  6   27  9   22 14   13  7     14 22    7 13    9 27
0  7   20 20   12  8   24 28     29 25   30 27    3  2
0  8   19  1    4 12   23 13     31 28   25 26    6  6
0  9   18  3  -22 11   -4  8     11 22    8  4    3 18
0 10   -1 19   13 23  -12  4     26 25   28 31    6  6
0 11   17  1    9 30   24 31     21 21    2 18   23  7
3  6   11 22    8  4    3 18     18  3   22 11    4  8
3  7   26 25   28 31    6  6      1 19   13 23   12  4
3  8   17  1    9 30   24 31     21 21    2 18   23  7
3  9   27  9   22 14   13  7     14 22    7 13    9 27
3 10   20 20  -12  8  -24 28     29 25   30 27    3  2
4  6    6  6  -25 26  -31 28     23 13   -4 12  -19  1
4  8   24 28   12  8   20 20      3  2   29 25   30 27
4 10  -17 19  -11 14   26 29    -19 17   14 11  -29 26
5  6    7 23   21 21   18  2     30  9   31 24    1 17
"""
ROT = (1, 2, 0, 7, 8, 6, 10, 11, 9, 4, 5, 3)
SITES = range(12)
OMEGA = set(range(32)) - {0, 5, 10, 15, 16}
SINGLE = {1, 2, 3, 17, 18, 19}
DOUBLE = {4, 8, 12}
SEEDS = {"A": 0, "B": 0x40000000, "C": 0x5fa18212006d651226001608000006}


def check(ok):
    if not ok:
        raise ValueError("Invalid construction data")


def template():
    # Each key (i,j,a,b) joins label a of site i to b of site j, i < j.
    links = {}
    for row in TABLE.strip().splitlines():
        i, j, *z = map(int, row.split())
        check(len(z) == 12)
        for _ in range(3):
            for n in range(6):
                a, b = z[2*n:2*n+2]
                key = (i,j,abs(a),b) if i < j else (j,i,b,abs(a))
                check(key not in links)
                links[key] = (n//3, int(a < 0))
            i, j = ROT[i], ROT[j]
    return links


def certify(links):
    """Check the finite data in the proof and return the incidence graph."""
    halves, neighbors = defaultdict(list), defaultdict(set)
    for key, (e,q) in links.items():
        i,j,a,b = key
        check(0 <= i < j < 12 and i//3 != j//3 and a in OMEGA and b in OMEGA)
        check(e in (0,1) and q in (0,1))
        halves[i,j,e].append((a,b,q))
        neighbors[i,a].add((j,b))
        neighbors[j,b].add((i,a))
    check(len(links) == 324 and len(halves) == 108 and len(neighbors) == 324)
    for triples in halves.values():
        check(len(triples) == 3)
        for x,y,z in zip(*triples):
            check(x ^ y ^ z == 0)
    triangles = set()
    for u, adj in neighbors.items():
        check(len(adj) == 2)
        v,w = sorted(adj)
        check(w in neighbors[v])
        triangles.add(tuple(sorted((u,v,w))))
    check(len(triangles) == 108)
    incidences = {}
    for t in sorted(triangles):
        check(len({i//3 for i,a in t}) == 3)
        types = {(a in SINGLE, a in DOUBLE) for i,a in t}
        check(len(types) == 1)
        se,sq = types.pop()
        for (i,a),(j,b) in combinations(t,2):
            key = i,j,a,b
            e,q = links[key]
            se ^= e
            sq ^= q
            # Different first coordinates distinguish the two parts.
            incidences[key] = ((0,i,j,e), (1,t))
        check(se == sq == 0)
    check(len(incidences) == len(links))
    return incidences


def basis(incidences):
    """Fundamental cycles. Process edges in lexicographic order."""
    tree = defaultdict(list)
    cycles = []
    for key, (u,v) in sorted(incidences.items()):
        paths = {u: [key]}
        todo = [u]
        while todo and v not in paths:
            x = todo.pop()
            for y,e in tree[x]:
                if y not in paths:
                    paths[y] = paths[x]+[e]
                    todo.append(y)
        if v in paths:
            cycles.append(paths[v])
        else:
            tree[u].append((v,key))
            tree[v].append((u,key))
    check(len(tree) == 216 and len(cycles) == 109)
    return cycles


def parameters(seed):
    if not 0 <= seed < 2**120:
        raise ValueError("Choose an integer from 0 through 2**120 - 1")
    links = template()
    for r, cycle in enumerate(basis(certify(links))):
        if (seed >> r) & 1:
            for key in cycle:
                e,q = links[key]
                links[key] = (e, q^1)
    mask = seed >> 109  # site 11 has bit 0
    for key, (e,q) in links.items():
        i,j,a,b = key
        links[key] = (e ^ (((mask >> i) ^ (mask >> j)) & 1), q)
    certify(links)
    return links


def internal(d):
    # d is the binary difference of two distinct local vertices.
    a, b = d & 3, (d >> 2) & 3
    return (a == 0 or b == 0, b == 0, a != 0, False)[d >> 4]


def edges(seed):
    """Yield the unordered edges, with each smaller endpoint first."""
    halves = defaultdict(list)
    for (i,j,a,b), (e,q) in parameters(seed).items():
        halves[i,j,e].append((a,b,q))
    for i in SITES:
        for x,y in combinations(range(64),2):
            if internal(x ^ y):
                yield 64*i+x, 64*i+y
        for j in range(i+1,12):
            for x in range(64):
                for y in range(64):
                    d = x ^ y
                    if i//3 == j//3:
                        yes = d < 32 and (d & 3) == ((d >> 2) & 3)
                    else:
                        yes = all(((a & x).bit_count() ^ (b & y).bit_count()) & 1 == q
                                  for a,b,q in halves[i,j,d >> 5])
                    if yes:
                        yield 64*i+x, 64*j+y


def graph6(seed):
    # Extended graph6 length, then the top triangle by columns.
    buf = bytearray((768*767//2)//6)
    for i,j in edges(seed):
        k = j*(j-1)//2+i
        buf[k//6] |= 32 >> (k%6)
    return b'~?K?' + bytes(x+63 for x in buf) + b'\n'


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seed', type=lambda s: int(s,0), help='generate one member')
    p.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    cases = SEEDS if args.seed is None else {f'{args.seed:030x}': args.seed}
    for label, seed in cases.items():
        dest = args.out / f'srg768_182_{label}.g6'
        dest.write_bytes(graph6(seed))
        print(dest.name, f'0x{seed:030x}')
