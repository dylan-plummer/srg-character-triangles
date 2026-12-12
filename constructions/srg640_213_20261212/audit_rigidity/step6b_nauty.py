"""nauty |Aut| and certificate hash for one member (optionally translated)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, hashlib, time, random
from lib import *
import pynauty
p = sys.argv[1]
A = read_g6(p)
tag = os.path.basename(p)[len(PREFIX):len(PREFIX)+14]
if len(sys.argv) > 2:
    rng = random.Random(int(sys.argv[2])); t = [rng.randrange(64) for _ in range(10)]
    perm = np.array([64*i + (x ^ t[i]) for i in range(10) for x in range(64)])
    A = A[np.ix_(perm, perm)]; tag += f'+t{t}'
g = pynauty.Graph(N)
for v in range(N):
    g.connect_vertex(v, [int(w) for w in np.nonzero(A[v])[0] if w > v])
t0 = time.time()
gens, g1, g2, orb, norb = pynauty.autgrp(g)
c = pynauty.certificate(g)
print(f'{tag} |Aut|={g1*10**g2:g} ngens={len(gens)} orbits={norb} cert={hashlib.sha256(c).hexdigest()[:16]} time={time.time()-t0:.0f}s', flush=True)
