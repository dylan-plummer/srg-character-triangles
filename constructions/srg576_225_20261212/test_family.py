"""Exhaust the four independent types of choices on a single line or edge.
Use NumPy only for the inverse transform and the small matrix identity.
"""
from itertools import islice
from functools import lru_cache
import numpy as np
from construct import BITS, D, V, blocks, dot

W = np.array([[1-2*dot(x,u) for x in V] for u in V],dtype=np.int32)
eigen = W[:,sorted(D)].sum(axis=1)


def require(test):
    if not test:
        raise ValueError("Family check failed")


@lru_cache(None)
def link(c, terms):
    m = np.zeros((64,64),dtype=np.int32)
    m[0,0] = c
    for u,v,sgn in terms:
        require(u and v and m[u,v]==0)
        m[u,v] = sgn
    a = W @ m @ W
    require(np.all((a==0)|(a==8)))
    require(np.all(a.sum(axis=0)==64*c) and np.all(a.sum(axis=1)==64*c))
    return True


def line_check(h):
    start = (0,30,63,108)[h]
    stop = (3,12,21,28)[h]
    n = (10,11,15,7)[h]
    # The other two parallel lines, or the other eight final edges, use the
    # same formulas up to site indexing and the location of their seed digits.
    seen = set()
    edge_sets = [set() for _ in range(3 if h!=3 else 1)]
    for digit in range(12 if h==0 else 1):
        for part in range(1<<n):
            seed = (digit<<BITS) + (part<<start)
            group = list(islice(blocks(seed),9*h,stop))
            output, rows = [], {}
            for e,(i,j,c,terms) in enumerate(group):
                link(c,tuple(terms))
                key = tuple(t for _,_,t in terms)
                output.append(key)
                edge_sets[e].add(key)
                for x,y,s in terms:
                    v,w = (i,x),(j,y)
                    rows.setdefault(v, {})[w] = s
                    rows.setdefault(w, {})[v] = s
            seen.add(tuple(output))
            for v,neighbors in rows.items():
                require(len(neighbors)==2)
                u,w = neighbors
                if w in rows[u]:
                    require(eigen[v[1]]==1 and neighbors[u]*neighbors[w]*rows[u][w]==-1)
                else:
                    opposite, = set(rows[u])-{v}
                    require(opposite in rows[w] and eigen[v[1]]+eigen[u[1]]==-6)
                    require(neighbors[u]*neighbors[w]*rows[u][opposite]*rows[w][opposite]==-1)
    require(len(seen)==(12 if h==0 else 1)<<n)
    print("Direction",h+1,"distinct choices",len(seen),"block counts",list(map(len,edge_sets)),flush=True)


if __name__=="__main__":
    for h in range(4):
        line_check(h)
    print("PASS all four component types")
