"""Generate the 704-vertex strongly regular graph and its family (standard Python 3.10+)."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path

BASE = Path(__file__).resolve().parent
SITES = range(11)
LABELS = set(range(1,32)) - {16}

# difference, high-bit parity, three signed pairs
TABLE = """
1 0    7 21    29 59    26 46
1 1   13  6    15 12     2 10
2 0   22 58    23 37     1 31
2 1    6 11     5 57     3 50
3 0   -9 29    22 14   -31 19
3 1   13 11    17  3    28  8
4 0   30 34    -9 59   -23 25
4 1  -12 24     4 28    -8  4
5 0  -15 24   -30 42    17 50
5 1   20  7    21 20     1 19
"""
INTERNAL = {16,17,18,20,21,23,24,25,26,30,32,33,34,35,36,37,40,42,44,47,
            48,49,50,52,53,54,56,58,59,61}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def template():
    """Normalize to i<j and place the high bit on the second label."""
    links = {}
    for row in TABLE.strip().splitlines():
        distance,e,*z = map(int,row.split())
        check(len(z)==6, 'row length')
        for x in SITES:
            y = (x+distance)%11
            for a,b in zip(z[::2], z[1::2]):
                u,v,d,q = abs(a),b%32,b//32,int(a<0)
                key = (x,y,u,v) if x<y else (y,x,v,u)
                check(key not in links, 'duplicate label pair')
                # After reversing endpoints, move bit 5 back to the right.
                links[key] = e,d,q^(e*d if x>y else 0)
    return dict(sorted(links.items()))


def local_spectrum():
    """Check the two quadratic forms against the physical connection set."""
    spectrum = [-2]*64
    spectrum[0] = 30
    for u in (16,32,48):
        spectrum[u] = -10
    exceptional = {}
    for w in range(1,16):
        a,b,c,d = [(w>>r)&1 for r in range(4)]
        g = a*b ^ a*d ^ c*d
        h = a*d ^ b*c
        u = w+16*g
        exceptional[u] = h
        spectrum[u+32*h] = 6
    for u in range(64):
        total = sum((-1)**((u&v).bit_count()) for v in INTERNAL)
        check(total == spectrum[u], 'internal character sum')
    return exceptional


SPECIAL = local_spectrum()


def xor(values):
    ans = 0
    for v in values:
        ans ^= v
    return ans


def equations(links):
    """Check the table. Return binary parity checks on changes to q and d."""
    rows, adj = defaultdict(list), defaultdict(set)
    index = {key:r for r,key in enumerate(links)}
    def qbit(key):
        return 1 << index[key]
    def dbit(key):
        return 1 << (330+index[key])

    for key,(e,d,q) in links.items():
        i,j,u,v = key
        check(0 <= i < j < 11 and u in LABELS and v in LABELS, 'invalid label')
        check({e,d,q} <= {0,1}, 'invalid bits')
        rows[i,j,e].append(key)
        adj[i,u].add((j,v))
        adj[j,v].add((i,u))
    check(len(links) == len(adj) == 330 and len(rows) == 110, 'sizes')
    for i,j in combinations(SITES,2):
        count = sum((i,j,e) in rows for e in (0,1))
        check(count == 2, 'site degrees')
    checks = []
    for line in rows.values():
        check(len(line) == 3, 'line size')
        for p in (2,3):
            check(xor(k[p] for k in line) == 0, 'labels on line')
        for p in (1,2):
            check(xor(links[k][p] for k in line) == 0, 'bits on line')
        checks.extend((xor(qbit(k) for k in line),xor(dbit(k) for k in line)))

    triangles = set()
    for u,neighbors in adj.items():
        check(len(neighbors) == 2, 'degree in triangle graph')
        v,w = sorted(neighbors)
        check(v in adj[w], 'missing triangle')
        triangles.add(tuple(sorted((u,v,w))))
    check(len(triangles) == 110, 'triangle count')
    for (i,u),(j,v),(k,w) in sorted(triangles):
        check(i<j<k, 'repeated site')
        a,b,c = (i,j,u,v),(i,k,u,w),(j,k,v,w)
        special = u in SPECIAL
        check(special == (v in SPECIAL) == (w in SPECIAL), 'triangle type')
        check(xor(links[x][0] for x in (a,b,c)) == special, 'triangle e')
        check(xor(links[x][1] for x in (a,b,c)) == 0, 'triangle d')
        checks.append(dbit(a)^dbit(b)^dbit(c))
        if special:
            for x in (a,b,c):
                check(links[x][1] == SPECIAL[x[2]]^SPECIAL[x[3]], 'lift')
                checks.append(dbit(x))
        target = (1 ^ SPECIAL[u]) if special else 0
        check(xor(links[x][2] for x in (a,b,c)) ^ (links[c][0]*links[a][1])
              == target, 'triangle signs')
        checks.append(qbit(a)^qbit(b)^qbit(c)^(dbit(a) if links[c][0] else 0))
    return checks


def kernel(checks, n):
    """Binary row elimination. Return pivot rows and free columns."""
    piv = {}
    for row in checks:
        while row:
            j = row.bit_length()-1
            if j not in piv:
                piv[j] = row
                break
            row ^= piv[j]
    return piv,[i for i in range(n) if i not in piv]


def parameters(seed, verbose=False):
    links = template()
    checks = equations(links)
    piv,free = kernel(checks,660)
    qdim = len(kernel([r & ((1<<330)-1) for r in checks],330)[1])
    if verbose:
        print('fixed d dimension', qdim, 'joint dimension', len(free),
              'total bits', len(free)+10)
    check(0 <= seed < (1 << (len(free)+10)), 'seed out of range')
    change = sum(1 << j for i,j in enumerate(free) if (seed >> i) & 1)
    for j in sorted(piv):
        change |= ((change & piv[j]).bit_count() & 1) << j
    mask = seed >> len(free)
    for r, (key,(e,d,q)) in enumerate(links.items()):
        i,j,u,v = key
        d ^= (change >> (r+330)) & 1
        q ^= (change >> r) & 1
        # Change the site bits, keeping the triangle identities.
        e ^= ((mask >> i) ^ (mask >> j)) & 1
        q ^= ((mask >> j) & 1)*d
        links[key] = e,d,q
    equations(links)
    return links


def edges(links):
    rows = defaultdict(list)
    for (i,j,u,v),(e,d,q) in links.items():
        rows[i,j,e].append((u,v+32*d,q))
    for i in SITES:
        for x,y in combinations(range(64),2):
            if (x^y) in INTERNAL:
                yield i*64+x,i*64+y
        for j in range(i+1,11):
            for x in range(64):
                for y in range(64):
                    row = rows.get((i,j,(x^y)>>5))
                    if row and all((((u&x).bit_count()+(v&y).bit_count()) & 1)==q
                                   for u,v,q in row):
                        yield i*64+x,j*64+y


def graph6(links):
    data = bytearray((704*703+11)//12)
    for u,v in edges(links):
        k = v*(v-1)//2+u
        data[k//6] |= 32 >> (k%6)
    return b'~?J?' + bytes(b+63 for b in data) + b'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed',type=lambda x:int(x,0))
    parser.add_argument('--out',type=Path,default=BASE)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    seeds = {'A':0,'B':1} if args.seed is None else {f'{args.seed:x}':args.seed}
    for label, seed in seeds.items():
        path = args.out / f'srg704_190_{label}.g6'
        path.write_bytes(graph6(parameters(seed,True)))
        print(path.name)
