"""Proposition 10.1 (no 20-clique in the 704 family): for each site distance j = 1..5 and each side of the table,
list the differences z with bit 16 = 1 and bit 32 = 0 that are orthogonal to the low parts of all six labels on that
side. The proof needs one side with none for j = 1,2,3,5. Labels are read from the printed table."""
import re, pathlib
tex = (pathlib.Path(__file__).resolve().parents[1] / 'constructions/srg704_190_20261212/construction.tex').read_text()
tab = tex.split('Signed pairs}\\\\')[1].split('\\midrule')[1].split('\\bottomrule')[0]
rows = {}
for line in tab.strip().split('\\\\'):
    if not line.strip(): continue
    c = [x.strip() for x in line.split('&')]
    rows[int(c[0]), int(c[1])] = [tuple(abs(int(v)) for v in re.findall(r'-?\d+', x)) for x in c[2:5]]
for j in range(1, 6):
    out = []
    for side in (0, 1):
        L = [p[side] % 32 for e in (0, 1) for p in rows[j, e]]
        Z = [z for z in range(16, 32) if all(bin(z & u).count('1') % 2 == 0 for u in L)]
        out.append(Z)
    print(f'j={j}: admissible z, left side {out[0]}, right side {out[1]}  ->', 'excluded' if not out[0] or not out[1] else 'allowed')
