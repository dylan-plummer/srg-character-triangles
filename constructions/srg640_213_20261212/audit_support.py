"""Recover all Walsh data from an exported graph. No construction tables required.

For each site pair, enumerate every signing on its nonconstant support.
Retain binary inverses whose squares have negative sign product. Finally
impose triangle products and count the possibilities independently.
"""
from collections import Counter, defaultdict
from math import prod
from pathlib import Path
import sys

import networkx as nx
import numpy as np


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def allowed(edge, c, terms, cycles, ref):
    # Encode a signing by the positions in which it differs from the input.
    n = len(terms)
    flips = np.arange(1 << n)
    weight = np.array([int(i).bit_count() for i in flips])
    for mask in cycles:
        flips = flips[(weight[flips & mask] & 1) == 0]
    good = ((c+n-2*weight == 0) | (c+n-2*weight == 8))
    # At (x,y), a term is negative iff the bit in the corresponding
    # column of the following array is 1. Repeated masks need only one test.
    masks = np.zeros((64,64), dtype=np.int32)
    for k,(u,v) in enumerate(terms):
        arr = np.outer(W[u], W[v])*ref[u,v]
        masks += ((arr < 0).astype(np.int32) << k)
    for m in np.unique(masks):
        flips = flips[good[flips ^ m]]
    check(len(flips) and 0 in flips, edge)
    return list(map(int,flips))


def audit(path):
    g = nx.read_graph6(path)
    a = nx.to_numpy_array(g, dtype=np.int32)
    check(a.shape == (640,640) and np.array_equal(a,a.T), "input matrix")
    own = {}
    graph = nx.Graph()
    coeffs = {}
    q = np.zeros((10,10),dtype=np.int32)
    for i in range(10):
        for j in range(i,10):
            tmp = W @ a[64*i:64*i+64,64*j:64*j+64] @ W
            check(not (tmp%64).any(), "Walsh integrality")
            tmp //= 64
            q[i,j] = q[j,i] = tmp[0,0]
            if i==j:
                check(np.array_equal(tmp, np.diag(tmp.diagonal())), "internal block")
                check(tmp[0,0]==21 and Counter(tmp.diagonal()[1:])=={5:21,-3:42}, i)
                own.update({(i,u):int(tmp[u,u]) for u in range(1,64)})
                continue
            check(tmp[0,0] in (16,24) and not (tmp % 8).any(), "cross block")
            b = tmp//8
            b[0,0] = 0
            terms = [tuple(map(int,t)) for t in np.argwhere(b)]
            check(len(terms)==(12 if tmp[0,0]==16 else 15), "edge count")
            for k,(u,v) in enumerate(terms):
                check(u*v and abs(b[u,v])==1, "off-diagonal support")
                graph.add_edge((i,u),(j,v), edge=(i,j), k=k, sign=int(b[u,v]))
            coeffs[i,j] = terms,b
    check(np.array_equal(q@q, 143*np.eye(10,dtype=np.int32)+2*q+4480), "quotient")
    check(set(graph)==set(own) and all(d==2 for _,d in graph.degree()), "cycles")
    parts = Counter()
    triangle = defaultdict(list)
    square = defaultdict(list)
    for nodes in nx.connected_components(graph):
        entries = [d for u,v,d in graph.subgraph(nodes).edges(data=True)]
        sign = prod(d['sign'] for d in entries)
        if len(nodes)==3:
            labels = {own[n] for n in nodes}
            check((labels,sign) in [({5},-1),({-3},1)], "triangle")
            parts[3,sign] += 1
            triangles = {d['edge']:d['k'] for d in entries}
            check(len(triangles)==3, "sites of triangle")
            triangle[tuple(sorted(triangles))].append(triangles)
        else:
            check(len(nodes)==4 and sign==-1, "square")
            check(all(own[u]+own[v]==2 for u,v in graph.subgraph(nodes).edges()), "types")
            parts[4,sign] += 1
            e, = {d['edge'] for d in entries}
            square[e].append(sum(1<<d['k'] for d in entries))
    check(parts=={(3,-1):20,(3,1):90,(4,-1):75}, "component counts")
    print(path.name, "component counts by size and product",dict(parts))
    options = {e:allowed(e, int(q[e])//8, t, square[e], b) for e,(t,b) in coeffs.items()}
    print("Local signing counts", dict(Counter((len(square[e]),len(s)) for e,s in options.items())))
    counts = Counter()
    for sites,rows in sorted(triangle.items()):
        c = []
        for e in sites:
            c.append(Counter(sum((value >> row[e] & 1) << i for i,row in enumerate(rows))
                             for value in options.pop(e)))
        # On each triangle the third flip bit equals the XOR of the first two.
        n = sum(cx*cy*c[2][x^y] for x,cx in c[0].items() for y,cy in c[1].items())
        counts[len(rows),n] += 1
    for e,opts in options.items():
        check(len(square[e])==3, "unassigned site pair")
        counts[0,len(opts)] += 1
    print("Counts by (triangles per block, valid joint signings)", dict(counts))
    total = prod(n**k for (_,n),k in counts.items())
    check(total==9*2**207, "family size")
    print("PASS exactly 9 * 2^207 labeled signings for this support")


W = np.array([[(-1)**((u&x).bit_count()) for x in range(64)] for u in range(64)], dtype=np.int32)
if __name__=='__main__':
    for filename in (sys.argv[1:] or [Path(__file__).with_name("srg640_213_A.g6")]):
        audit(Path(filename))
