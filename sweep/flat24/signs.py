"""For each A-set class: all valid sign vectors (no normalization) and whether they form a single orbit under
translation, i.e. eps' = eps * (-1)^{a.c} for some c. If so for both 6-dimensional classes, no A-set spans >= 7 dims:
a 7-dim A-set projects (along t outside A u (A+A)) onto a 6-dim one, and the lift multiplies a valid sign vector by
(-1)^beta with beta then linear on the span, so the lift does not raise the dimension."""
import json, itertools, numpy as np
cls = json.load(open('asets_F2_6.json'))
X = np.array([[1 if bin(a & x).count('1') % 2 == 0 else -1 for x in range(64)] for a in range(64)])
allsigns = np.array(list(itertools.product((1, -1), repeat=15)))
for c in cls:
    A = c['A']; S = allsigns @ X[A]
    valid = allsigns[np.all((S == 5) | (S == -3), axis=1)]
    e0 = valid[0]
    trans = {tuple(e0 * X[A][:, x]) for x in range(64)}
    print(f"dim {c['dim']} lines {c['internal_lines']}: valid sign vectors {len(valid)}, translation orbit of one of them {len(trans)}, "
          f"all valid are translates: {all(tuple(v) in trans for v in valid)}")
