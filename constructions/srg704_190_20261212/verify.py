"""Check graph6 files directly. Standard library only. Does not use construct.py."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def decode(data):
    raw = data.removeprefix(b'>>graph6<<').rstrip(b'\r\n')
    require(all(63 <= b <= 126 for b in raw), "Bad graph6 alphabet")
    require(len(raw) >= 4 and raw[0] == 126 and raw[1] != 126, "Expected 18-bit order")
    n = 0
    for x in raw[1:4]:
        n = 64*n + x-63
    require(n == 704, f"Order {n}")
    require(6*(len(raw)-4) == n*(n-1)//2+2 and (raw[-1]-63)%4 == 0, "Wrong graph6 length")
    bits = ((x-63) >> b & 1 for x in raw[4:] for b in reversed(range(6)))
    rows = [0]*n
    for v in range(n):
        for u in range(v):
            if next(bits):
                rows[v] |= 1 << u
                rows[u] |= 1 << v
    return rows


def indices(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask -= low


def verify(path):
    data = path.read_bytes()
    rows = decode(data)
    counts, through = Counter(), Counter()
    for v, neighbors in enumerate(rows):
        require(not (neighbors >> v & 1), f"Loop at {v}")
        require(neighbors.bit_count() == 190, f"Degree at {v}")
        for u in range(v):
            edge = neighbors >> u & 1
            require(edge == (rows[u] >> v & 1), f"Asymmetric at {u},{v}")
            common = neighbors & rows[u]
            c = common.bit_count()
            require(c == (54 if edge else 50), f"Pair {u},{v} has {c} common neighbors")
            counts[edge,c] += 1
            if edge:
                # A K4 containing uv is exactly an edge inside the common neighborhood.
                twice = sum((common & rows[w]).bit_count() for w in indices(common))
                through[twice//2] += 1
    require(counts == {(1,54): 704*190//2, (0,50): 704*513//2}, "Wrong totals")
    six = sum(x*y for x,y in through.items())
    require(six%6 == 0, "K4 count")
    print(path.name, sha256(data).hexdigest())
    print("  PASS (704,190,54,50)", dict(counts))
    print("  K4 total", six//6, "minimum through an edge", min(through),
          "attained on", through[min(through)], "edges")
    return min(through)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        for path in sys.argv[1:]:
            verify(Path(path))
    else:
        base = Path(__file__).resolve().parent
        minima = [verify(base / f'srg704_190_{s}.g6') for s in 'AB']
        require(len(set(minima)) == 2, "Unexpected edge invariants")
        print("PASS pairwise nonisomorphic")
