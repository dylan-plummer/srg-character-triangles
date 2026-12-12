"""576/225 witnesses: srg check, character-basis components, |Aut| and site partition, block degrees, and the class
(Theorem 11.8 of the preprint) of the coupling set of every degree-24 block at each end."""
import sys, json, hashlib, numpy as np, networkx as nx, pynauty, igraph as ig
from scipy.sparse.csgraph import connected_components
CL = json.load(open('../../sweep/flat24/asets_F2_6.json'))
pts = list(range(1, 64))
lines = sorted({frozenset({a, b, a ^ b}) for a in pts for b in pts if a < b}, key=sorted); L = len(lines)
E = [(p - 1, 63 + i) for i, l in enumerate(lines) for p in l]
base = ig.Graph(n=63 + L, edges=E)
def canon(sel):
    col = [0] * 63 + [1] * L
    for a in sel: col[a - 1] = 2
    perm = base.canonical_permutation(color=col)
    pos = [0] * len(perm)
    for i, v in enumerate(perm): pos[v] = i
    newcol = [0] * len(pos)
    for v, c in enumerate(col): newcol[pos[v]] = c
    return hash((tuple(sorted(tuple(sorted((pos[a], pos[b]))) for a, b in E)), tuple(newcol)))
classkey = {canon(c['A']): f"dim {c['dim']}, {c['internal_lines']} lines" for c in CL}
H = np.array([[(-1) ** bin(u & x).count('1') for x in range(64)] for u in range(64)]) / 8
Wm = np.kron(np.eye(9), H); I = np.eye(576, dtype=np.int64)
for name in sys.argv[1:]:
    A = nx.to_numpy_array(nx.from_graph6_bytes(open(name, 'rb').read().strip()), nodelist=range(576), dtype=np.int64)
    ok = np.array_equal(A @ A, 141 * I - 6 * A + 90) if False else np.array_equal(A @ A, 225 * I + 84 * A + 90 * (1 - I - A))
    T = np.round(Wm @ A @ Wm.T, 6)
    idx = [r for r in range(576) if r % 64]
    off = np.abs(T[np.ix_(idx, idx)]) > 1e-9; np.fill_diagonal(off, False)
    nc, lab = connected_components(off, directed=False); cen = {}; bad = 0
    for c in range(nc):
        mem = [idx[k] for k in np.flatnonzero(lab == c)]
        ev = set(np.round(np.linalg.eigvalsh(T[np.ix_(mem, mem)]), 6)); bad += not ev <= {9.0, -15.0}
        key = (len(mem), len({x // 64 for x in mem}), tuple(sorted(T[x, x] for x in mem))); cen[key] = cen.get(key, 0) + 1
    degs = sorted({int(round(T[64 * i, 64 * j])) for i in range(9) for j in range(9) if i != j})
    used = {}
    for i in range(9):
        for j in range(9):
            if i == j or int(round(T[64 * i, 64 * j])) != 24: continue
            C = [u for u in range(1, 64) if any(abs(T[64 * i + u, 64 * j + v]) > 1e-9 for v in range(1, 64))]
            kk = classkey.get(canon(tuple(C)), f'not a flat 15-set class ({len(C)} chars)')
            used[kk] = used.get(kk, 0) + 1
    g = pynauty.Graph(576, adjacency_dict={v: np.flatnonzero(A[v]).tolist() for v in range(576)})
    gens, s1, s2, orb, norb = pynauty.autgrp(g)
    sites_ok = all(len({p[v] // 64 for v in range(s * 64, s * 64 + 64)}) == 1 for p in gens for s in range(9))
    print(f'{name}: srg(576,225,84,90) {ok}; components {cen} bad {bad}; block degrees {degs}; |Aut| {round(s1 * 10 ** s2)}, sites preserved {sites_ok}', flush=True)
    print(f'   degree-24 coupling sets (ordered site pairs): {used}', flush=True)
