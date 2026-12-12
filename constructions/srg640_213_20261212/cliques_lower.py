"""Prove a family-wide lower bound of 64 twelve-cliques.

For two site pairs, check that the complete local sign family is one orbit
of the translations. Count explicit cliques of split type 8+4 in A.
"""
from itertools import combinations
from pathlib import Path
from construct import petersen_block, small_blocks
from rigidity import rank
from verify import decode, indices, require

rows = decode(Path(__file__).with_name('srg640_213_A.g6').read_bytes())


def edge(i, j):
    return (rows[i] >> j) & 1


def clique(T):
    return all(edge(a,b) for a,b in combinations(T,2))


def check(blocks, dimension):
    ref = blocks[0]
    i,j,c,terms = ref
    support = [(u,v) for u,v,_ in terms]
    require(all(b[:3]==ref[:3] and [(x,y) for x,y,t in b[3]]==support
                for b in blocks), "support changed")
    h = rank((u<<6)|v for u,v in support)
    signs = {tuple(t for x,y,t in b[3]) for b in blocks}
    require(h==dimension and len(signs)==2**h, "local orbit size")
    counts = []
    for high in range(8):
        S = [64*i+8*high+x for x in range(8)]
        require(clique(S), "eight-set")
        common = ((1<<64)-1) << (64*j)
        for v in S:
            common &= rows[v]
        counts.append(sum(clique(U) for U in combinations(indices(common),4)))
    require(counts==[4]*8, "extension count")
    print("Sites", i,j, "rank", h, "signings", len(signs), "extensions", *counts)


check([petersen_block(1,m) for m in range(32)],5)
# On the last edge of the last triple, x^y runs over all linear forms
# and the last phase is arbitrary. Set y=0 and vary x.
check([list(small_blocks(4,x+(phase<<12)))[2] for x in range(8) for phase in range(8)],6)
print("PASS at least 64 twelve-cliques in each member")
