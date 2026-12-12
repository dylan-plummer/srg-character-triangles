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
    require(n == 672, f"Order {n}")
    require(6*(len(raw)-4) == n*(n-1)//2, "Wrong graph6 length")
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


def certify_group(rows, profiles, label):
    """Give matching upper and lower bounds without a graph library."""
    n = len(rows)
    def index(vals):
        classes = {}
        return [classes.setdefault(c, len(classes)) for c in vals]

    def refine(cols):
        while True:
            new = index((cols[i], tuple(sorted(cols[v] for v in indices(row))))
                        for i, row in enumerate(rows))
            if new == cols:
                return cols
            cols = new

    colors = refine(index(tuple(sorted(p.items())) for p in profiles))
    # Check an explicit subgroup of order 21, 42 or 1 on the actual file.
    perms = []
    if label != 'E':
        for i in range(21):
            for t in ([0, 19] if label == 'B' else [0]):
                perm = []
                for j in range(21):
                    h = (i%7 + pow(2, i//7)* (j%7)) % 7 + 7*((i//7 + j//7) % 3)
                    perm.extend(32*h + (x ^ t) for x in range(32))
                require(len(set(perm)) == n, "Permutation")
                for u in range(n):
                    require(all((rows[perm[u]] >> perm[v]) & 1 for v in indices(rows[u])),
                            "Automorphism")
                perms.append(perm)
    else:
        perms.append(list(range(n)))
    require(len({p[0] for p in perms}) == len(perms), "Images of 0")
    require(colors.count(colors[0]) == len(perms), "Orbit bound")
    rooted = refine(index((c, i == 0) for i, c in enumerate(colors)))
    require(len(set(rooted)) == n, "Point stabilizer bound")
    print("  automorphism order", len(perms), "colors", len(set(colors)),
          "colors after fixing vertex 0", len(set(rooted)))


def verify(path, label=None):
    data = path.read_bytes()
    rows = decode(data)
    counts, through = Counter(), Counter()
    profiles = [Counter() for row in rows]
    for v, neighbors in enumerate(rows):
        require(not (neighbors >> v & 1), f"Loop at {v}")
        require(neighbors.bit_count() == 183, f"Degree at {v}")
        for u in range(v):
            edge = neighbors >> u & 1
            require(edge == (rows[u] >> v & 1), f"Asymmetric at {u},{v}")
            common = neighbors & rows[u]
            c = common.bit_count()
            require(c == (54 if edge else 48), f"Pair {u},{v} has {c} common neighbors")
            counts[edge,c] += 1
            if edge:
                # A K4 containing uv is exactly an edge inside the common neighborhood.
                twice = sum((common & rows[w]).bit_count() for w in indices(common))
                through[twice//2] += 1
                profiles[u][twice//2] += 1
                profiles[v][twice//2] += 1
    require(counts == {(1,54): 672*183//2, (0,48): 672*488//2}, "Wrong totals")
    six = sum(x*y for x,y in through.items())
    require(six%6 == 0, "K4 count")
    print(path.name, sha256(data).hexdigest())
    print("  PASS (672,183,54,48)", dict(counts))
    print("  K4 total", six//6, "minimum through an edge", min(through),
          "attained on", through[min(through)], "edges")
    if label:
        certify_group(rows, profiles, label)
    return six//6


if __name__ == '__main__':
    if len(sys.argv) > 1:
        for path in sys.argv[1:]:
            verify(Path(path))
    else:
        base = Path(__file__).resolve().parent
        totals = [verify(base / f'srg672_183_{s}.g6', s) for s in 'ABCDE']
        require(len(set(totals)) == 5, "Repeated four-clique counts")
        print("PASS pairwise nonisomorphic")
