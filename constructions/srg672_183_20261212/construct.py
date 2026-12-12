"""Build SRG(672,183,54,48) from the short tables. Standard library, Python 3.10+."""
import argparse
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parent
P = (4, 12, 20, 28)
EXAMPLE_E = 0x123456789abcdef0123456789abcdef0123456789abcdef


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def multiply(i, d):
    # a + 7b represents (a,b) in C7 semidirect C3.
    return (i % 7 + (1 << (i // 7)) * (d % 7)) % 7 + 7*((i//7 + d//7) % 3)


def table(name):
    lines = (BASE / 'tables.txt').read_text().splitlines()
    start = next(i for i, row in enumerate(lines) if row.startswith(name + ' '))
    special = set(map(int, lines[start].split()[1:]))
    data = {}
    for line in lines[start+1:start+10]:
        d, *parts = map(int, line.split())
        data[d] = [(abs(u), v, int(u < 0)) for u, v in zip(parts[::2], parts[1::2])]
    data[7] = [(x, x, int(x in special)) for x in P]
    require(len(special) == 3 and xor(special) == 0 and len(special.intersection(P)) == 1,
            'special line')
    return special, data


def xor(items):
    x = 0
    for a in items:
        x ^= a
    return x


def expand(data):
    # Orient each edge by left translating one of the ten representatives.
    return {(i, multiply(i, d)): row for i in range(21) for d, row in data.items()}


def check(special, rows):
    """Check the character graph, with one bit variable per signed pair.
    Return one homogeneous parity equation per site pair and per triangle.
    """
    require(len({tuple(sorted(e)) for e in rows}) == len(rows) == 210, 'site pairs')
    adj = defaultdict(dict)
    equations = []
    var = 0
    for (i, j), triples in rows.items():
        n = len(triples)
        require(n == (4 if i % 7 == j % 7 else 3), 'length')
        for side in (0, 1):
            s = {p[side] for p in triples}
            require(len(s) == n and s.issubset(range(1, 32)) and xor(s) == 0, 'flat')
        require(xor(q for _, _, q in triples) == n-3, 'sign parity')
        equations.append(((1 << n)-1) << var)
        for u, v, q in triples:
            a, b = (i, u), (j, v)
            adj[a][b] = adj[b][a] = (q, 1 << var)
            var += 1
    require(var == 651 and len(adj) == 651, 'character count')
    for a, neighbors in adj.items():
        require(len(neighbors) == 2, 'character degree')
        b, c = sorted(neighbors)
        require(c in adj[b], 'triangle closure')
        if a > b:
            continue
        signs = [u in special for _, u in (a, b, c)]
        require(len(set(signs)) == 1, 'inconsistent character type')
        links = adj[a][b], adj[a][c], adj[b][c]
        require(xor(q for q, _ in links) == signs[0], 'triangle parity')
        equations.append(xor(bit for _, bit in links))
    require(len(equations) == 427, 'triangle count')
    return equations


def flips(equations, seed):
    """Use the bits of seed in ascending order of free column."""
    pivots = {}
    for mask in equations:
        while mask:
            k = mask.bit_length()-1
            if k not in pivots:
                pivots[k] = mask
                break
            mask ^= pivots[k]
    free = 651-len(pivots)
    require(0 <= seed < 1 << free, f'seed must fit in {free} bits')
    z = 0
    for k in range(651):
        if k in pivots:
            b = (z & pivots[k]).bit_count() % 2
        else:
            b, seed = seed & 1, seed >> 1
        z |= b << k
    return z, free


def variant(name, seed):
    special, data = table(name)
    rows = expand(data)
    z, dim = flips(check(special, rows), seed)
    altered = {}
    for e, triples in rows.items():
        altered[e] = []
        for u, v, q in triples:
            altered[e].append((u, v, q ^ (z & 1)))
            z >>= 1
    check(special, altered)
    return special, altered, dim


def graph(special, rows):
    # Use linear equations for the three-entry rows. For four entries,
    # adjacency means that exactly one of the four equations fails.
    bit = [[(x & u).bit_count() % 2 for x in range(32)] for u in range(32)]
    adj = [0]*672

    def add(a, b):
        adj[a] |= 1 << b
        adj[b] |= 1 << a

    for i in range(21):
        for y in range(32):
            for x in range(y):
                if all(bit[u][x ^ y] == 0 for u in special):
                    add(32*i+x, 32*i+y)
    for (i, j), triples in rows.items():
        target = len(triples)-3
        for x in range(32):
            tests = [(bit[v], bit[u][x] ^ q) for u, v, q in triples]
            for y in range(32):
                if sum(t[y] ^ b for t, b in tests) == target:
                    add(32*i+x, 32*j+y)
    return adj


def graph6(adj):
    n = len(adj)
    data = bytearray([126, 63+(n >> 12), 63+((n >> 6) & 63), 63+(n & 63)])
    acc = size = 0
    for v, nbr in enumerate(adj):
        for u in range(v):
            acc = 2*acc + ((nbr >> u) & 1)
            size += 1
            if size == 6:
                data.append(63+acc)
                acc = size = 0
    if size:
        data.append(63+(acc << (6-size)))
    return bytes(data) + b'\n'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--template', choices=list('ABCD'))
    p.add_argument('--seed', type=lambda t: int(t, 0))
    p.add_argument('--out', type=Path, default=BASE / 'regenerated')
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.template is None and args.seed is None:
        cases = [(s, s, 0) for s in 'ABCD'] + [('E', 'A', EXAMPLE_E)]
    else:
        s, seed = args.template or 'A', args.seed or 0
        cases = [(s if seed == 0 else f'{s}_{seed:x}', s, seed)]
    for label, name, seed in cases:
        special, rows, dim = variant(name, seed)
        path = args.out / f'srg672_183_{label}.g6'
        path.write_bytes(graph6(graph(special, rows)))
        print(path.name, 'template', name, 'free sign bits', dim, 'seed', hex(seed))


if __name__ == '__main__':
    main()
