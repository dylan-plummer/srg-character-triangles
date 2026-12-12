"""Rebuild A from the LaTeX tables without importing construct.py or tables.txt."""
from itertools import combinations
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent


def require(ok, what):
    if not ok:
        raise ValueError(what)


def product(i, j):
    b, a = divmod(i, 7)
    d, c = divmod(j, 7)
    return 7*((b+d) % 3) + (a + c*pow(2, b, 7)) % 7


def chi(u, x):
    return (-1) ** ((u & x).bit_count())


def edge(i, u, j, v):
    return tuple(sorted(((i, u), (j, v))))


def table_data():
    tex = (BASE / 'construction.tex').read_text()
    data = []
    for tab in tex.split(r'\midrule')[1:3]:
        lines = tab.split(r'\bottomrule')[0].strip().splitlines()
        data.append([tuple(int(t) for t in re.findall(r'-?\d+', line)) for line in lines])
    rules, reps = data
    require(len(rules) == 9 and len(reps) == 11, 'tables')
    sign, blocks = {}, {}
    for i in range(21):
        for row in rules:
            d = row[0]
            j = product(i, d)
            terms = []
            for u, v in zip(row[1::2], row[2::2]):
                e = edge(i, abs(u), j, v)
                sign[e] = -1 if u < 0 else 1
                terms.append((abs(u), v, sign[e]))
            blocks[i, j] = terms
    require(len(sign) == 567 and len(blocks) == 189, 'rows')
    all_tris, used = set(), set()
    for a, b, c, u, v, w, nneg, length in reps:
        orbit = {tuple(sorted(((product(g, a), u), (product(g, b), v), (product(g, c), w))))
                 for g in range(21)}
        require(len(orbit) == length, 'orbit size')
        for tri in orbit:
            require(not used.intersection(tri), 'overlap')
            used.update(tri)
            signs = [sign[pair] for pair in combinations(tri, 2)]
            require(signs.count(-1) == nneg, 'negative edges')
            for _, label in tri:
                require((nneg % 2 == 1) == (label in (7, 11)), 'sign product')
        all_tris.update(orbit)
    require(len(all_tris) == 189 and used ==
            {(i, u) for i in range(21) for u in range(1, 32) if u % 8 != 4}, 'coverage')
    print('PASS triangle table, 189 triangles covering 567 characters between groups')
    link = {tuple(sorted(i for i, _ in tri if i)) for tri in all_tris if tri[0][0] == 0}
    tree = tex.split(r'\begin{gathered}')[1].split(r'\end{gathered}')[0]
    edges = {tuple(sorted((int(a), int(b)))) for a, b in re.findall(r'\((\d+),(\d+)\)', tree)}
    reach = {1}
    for _ in range(17):
        for e in edges:
            if reach.intersection(e):
                reach.update(e)
    require(len(edges) == 17 and edges <= link and len(reach) == 18, 'tree')
    print('PASS spanning tree in the link of site 0')
    return blocks


def rebuild(blocks):
    def adjacent(i, x, j, y):
        z = x ^ y
        if i == j:
            return int(z != 0 and chi(7, z) == chi(11, z) == 1)
        if i % 7 == j % 7:
            val = 2 + chi(4, z) - chi(12, z) + chi(20, z) + chi(28, z)
        else:
            if (i, j) not in blocks:
                i, j, x, y = j, i, y, x
            val = 1 + sum(s*chi(u, x)*chi(v, y) for u, v, s in blocks[i, j])
        require(val in (0, 4), 'block entry')
        return val // 4

    bits = ''.join(str(adjacent(u//32, u%32, v//32, v%32))
                   for v in range(672) for u in range(v))
    raw = b'~?I_' + bytes(63+int(bits[i:i+6], 2) for i in range(0, len(bits), 6)) + b'\n'
    require(raw == (BASE / 'srg672_183_A.g6').read_bytes(), 'file comparison')
    print('PASS graph A identical byte for byte')


if __name__ == '__main__':
    rebuild(table_data())
