"""Audit graph6 independently of construct.py. No third-party dependencies."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from collections import Counter
import sys

def decode(data):
    raw = data.removesuffix(b'\n')
    assert all(63 <= x <= 126 for x in raw)
    assert raw[0] == 126 and raw[1] != 126
    n = sum((x-63) << k for x, k in zip(raw[1:4], (12,6,0)))
    assert n == 576 and len(raw) == 4 + n*(n-1)//12
    stream = iter((c-63) >> t & 1 for c in raw[4:] for t in reversed(range(6)))
    rows = [0]*n
    for v in range(n):
        for u in range(v):
            if next(stream):
                rows[u] |= 1 << v
                rows[v] |= 1 << u
    assert next(stream, None) is None
    return rows

def verify(path):
    data = path.read_bytes()
    adj = decode(data)
    assert all(not (m >> v & 1) and m.bit_count() == 200 for v, m in enumerate(adj))
    counts = Counter()
    for u,v in combinations(range(576),2):
        edge = adj[u] >> v & 1
        assert edge == adj[v] >> u & 1
        size = (adj[u] & adj[v]).bit_count()
        assert size == (64 if edge else 72), (u,v,edge,size)
        counts[edge] += 1
    assert (counts[1], counts[0]) == (57600, 108000)
    # Recurse on smaller indices. Prune whenever too few candidates remain.
    def count(m, k):
        if k == 1:
            return m.bit_count()
        total = 0
        while m.bit_count() >= k:
            v = m.bit_length() - 1
            m ^= 1 << v
            total += count(m & adj[v], k-1)
        return total
    c8 = count((1<<576)-1, 8)
    print(path.name, sha256(data).hexdigest())
    print("576 degrees 200,", counts[1], "edges with 64 common neighbors,",
          counts[0], "nonedges with 72 common neighbors,", c8, "8-cliques", flush=True)
    return c8

if __name__ == "__main__":
    files = list(map(Path, sys.argv[1:])) or sorted(Path(".").glob("srg576_200_[ABCD].g6"))
    assert files
    counts = [verify(path) for path in files]
    if not sys.argv[1:]:
        assert counts == [632,672,584,544]
