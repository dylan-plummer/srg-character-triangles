"""Generate SRGs with parameters (768,177,36,42). Python 3.10+, no packages."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path

BASE = Path(__file__).resolve().parent
SITES = range(12)
LABELS = set(range(1,32)) - {16}
SPECIAL = {1,2,3,4,8,12,17,18,19,20,24,28}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rotation(i, r):
    return i//3 * 3 + (i+r)%3


def template(name):
    """Normalize each pair to i<j and put its high bit on the right."""
    links = {}
    for row in (BASE / (name+'.txt')).read_text().splitlines():
        i,j,e,*z = map(int,row.split())
        check(len(z) == 6, 'row length')
        for r in (range(3) if name == 'A' else range(1)):
            x,y = rotation(i,r),rotation(j,r)
            for a,b in zip(z[::2], z[1::2]):
                u,v,d,q = abs(a),b%32,b//32,int(a<0)
                key = (x,y,u,v) if x<y else (y,x,v,u)
                check(key not in links, 'duplicate label pair')
                # Moving the high bit to the other end changes q by ed.
                links[key] = e,d,q^(e*d if x>y else 0)
    return dict(sorted(links.items()))


def xor(values):
    ans = 0
    for v in values:
        ans ^= v
    return ans


def exceptional(u):
    """When u is special, u+32*exceptional(u) has diagonal entry -7."""
    return int(u not in (20,24,28))


def equations(links):
    """Check the table. Return binary parity checks on changes to q and d."""
    rows, adj = defaultdict(list), defaultdict(set)
    index = {key:r for r,key in enumerate(links)}
    def qbit(key):
        return 1 << index[key]
    def dbit(key):
        return 1 << (360+index[key])

    for key,(e,d,q) in links.items():
        i,j,u,v = key
        check(0 <= i < j < 12 and u in LABELS and v in LABELS, 'invalid label')
        check({e,d,q} <= {0,1}, 'invalid bits')
        rows[i,j,e].append(key)
        adj[i,u].add((j,v))
        adj[j,v].add((i,u))
    check(len(links) == len(adj) == 360 and len(rows) == 120, 'sizes')
    for i,j in combinations(SITES,2):
        count = sum((i,j,e) in rows for e in (0,1))
        check(count == 1+(i//3 != j//3), 'site degrees')
    for r in range(0,12,3):
        check(xor(e for i,j,e in rows if i//3 == j//3 == r//3) == 1, 'label 32')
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
    check(len(triangles) == 120, 'triangle count')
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
                check(links[x][1] == exceptional(x[2])^exceptional(x[3]), 'lift')
                checks.append(dbit(x))
        target = exceptional(u) if special else 1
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


def parameters(name, seed, verbose=False):
    links = template(name)
    checks = equations(links)
    piv,free = kernel(checks,720)
    qdim = len(kernel([r & ((1<<360)-1) for r in checks],360)[1])
    if verbose:
        print(name, 'fixed d dimension', qdim, 'joint dimension', len(free),
              'total bits', len(free)+11)
    check(0 <= seed < (1 << (len(free)+11)), 'seed out of range')
    change = sum(1 << j for i,j in enumerate(free) if (seed >> i) & 1)
    for j in sorted(piv):
        change |= ((change & piv[j]).bit_count() & 1) << j
    mask = seed >> len(free)
    for r, (key,(e,d,q)) in enumerate(links.items()):
        i,j,u,v = key
        d ^= (change >> (r+360)) & 1
        q ^= (change >> r) & 1
        # Change the site bits, keeping the triangle identities.
        e ^= ((mask >> i) ^ (mask >> j)) & 1
        q ^= ((mask >> j) & 1)*d
        links[key] = e,d,q
    equations(links)
    return links


def internal(x):
    """Input is a nonzero 6-bit difference."""
    a,b = x & 3,(x >> 2) & 3
    return (a != 0 and b != 0, False, a == 0, b == 0)[x >> 4]


def edges(links):
    rows = defaultdict(list)
    for (i,j,u,v),(e,d,q) in links.items():
        rows[i,j,e].append((u,v+32*d,q))
    for i in SITES:
        for x,y in combinations(range(64),2):
            if internal(x^y):
                yield i*64+x,i*64+y
        for j in range(i+1,12):
            for x in range(64):
                for y in range(64):
                    row = rows.get((i,j,(x^y)>>5))
                    if row and all((((u&x).bit_count()+(v&y).bit_count()) & 1)==q
                                   for u,v,q in row):
                        yield i*64+x,j*64+y


def graph6(links):
    data = bytearray(768*767//12)
    for u,v in edges(links):
        k = v*(v-1)//2+u
        data[k//6] |= 32 >> (k%6)
    return b'~?K?' + bytes(b+63 for b in data) + b'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--template',choices=['A','B'])
    parser.add_argument('--seed',type=lambda x:int(x,0),default=0)
    parser.add_argument('--out',type=Path,default=BASE)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for label in args.template or 'AB':
        suffix = f'_{args.seed:x}' if args.seed else ''
        path = args.out / f'srg768_177_{label}{suffix}.g6'
        path.write_bytes(graph6(parameters(label,args.seed,True)))
        print(path.name)
