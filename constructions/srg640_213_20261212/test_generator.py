"""Verify all local generator choices against support recovered from file A.

The routine independently computes the admissible block signings by inverse
Walsh transform, then checks that generated tuples are distinct and obey the
triangle products. The expected counts come from audit_support.py.
"""
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
import networkx as nx
import numpy as np
from audit_support import allowed, check, W
from construct import large_blocks, small_blocks, petersen_block, WIDTH


graph = nx.read_graph6(Path(__file__).with_name('srg640_213_A.g6'))
A = nx.to_numpy_array(graph, dtype=np.int32)


def audit(groups, expected, n):
    def get_data(ref):
        i,j,c,terms = ref
        block = A[i*64:i*64+64,j*64:j*64+64]
        b = W @ block @ W
        check(not (b%512).any(), "Walsh integrality")
        b //= 512
        check(b[0,0]==c and np.count_nonzero(b)==1+len(terms), "support size")
        sites = [(x,y) for x,y,_ in terms]
        check(len(set(sites))==len(sites) and all(b[x,y]==s for x,y,s in terms), "support")
        masks = [15<<h for h in range(n,len(terms),4)]
        candidates = allowed((i,j),c,sites,masks,b)
        orig = sum((s<0)<<h for h,(_,_,s) in enumerate(terms))
        return ((i,j,c),sites,orig,{orig^k for k in candidates})
    it = iter(groups)
    ref = next(it)
    data = [get_data(t) for t in ref]
    def bits(g):
        idx = []
        for (i,j,c,terms),(key,sites,orig,opts) in zip(g,data,strict=True):
            check((i,j,c)==key and [(x,y) for x,y,s in terms]==sites,"support mismatch")
            code = sum((s<0)<<h for h,(_,_,s) in enumerate(terms))
            check(code in opts and all(abs(s)==1 for x,y,s in terms), "local signs")
            idx.append(code ^ orig)
        if n:
            check((idx[0]^idx[1]^idx[2]) & ((1<<n)-1)==0,"triangle signs")
        return tuple(idx)
    found = {bits(ref)}
    for g in it:
        z = bits(g)
        check(z not in found, "duplicate")
        found.add(z)
    check(len(found)==expected, "count mismatch")
    return len(found)


large = [audit((list(large_blocks(k,d,a)) for a in range(1 if w==11 else 12)
                for d in range(1<<w)), 2048 if w==11 else 12288,15)
         for k,w in enumerate(WIDTH)]
print("Four-bit triples",large,flush=True)
small = [audit((list(small_blocks(k,d)) for d in range(32768)),32768,7) for k in range(5)]
print("Three-bit triples",small,flush=True)
pet = [audit(([petersen_block(k,d)] for d in range(32)),32,0) for k in range(15)]
print("Petersen edges",pet)
check(prod(large+small+pet) == 9<<207,"product")
print("PASS all local generator choices")
