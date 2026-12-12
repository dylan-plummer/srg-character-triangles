"""Reproduce the first discovery D. This replaces the first two directions of A."""
from pathlib import Path
from construct import blocks, construct, graph6, dot

R = [3,4,5,6,7,8,9,10,11,12,15,21,22,25,26]
NEG = [32660,32195,599]
L = [[1,8,2,4],[1,2,4,8],[1,2,12,8]]
Q = [23,37,50]


def label(i,z):
    t = 0
    for k,a in enumerate(L[i%3]):
        if z>>k&1:
            t ^= a
    return ((t&7)<<1) ^ (17*(t>>3)) ^ (51*(22268>>t&1))


def alternate():
    for index,(i,j,c,terms) in enumerate(blocks(0)):
        k = index%3
        if index<9:
            terms = [(x,x,-(-1)**(NEG[k]>>t&1)) for t,x in enumerate(R)]
        elif index<18:
            terms = []
            for z in range(1,16):
                p,q,r,s = (z>>t&1 for t in range(4))
                products = p*q + 2*p*r + 4*p*s + 8*q*r + 16*q*s + 32*r*s
                terms.append((label(k,z),label(k+1,z),-(-1)**dot(products,Q[k])))
        yield i,j,c,terms


if __name__ == "__main__":
    Path('srg576_225_D.g6').write_bytes(graph6(construct(0, alternate())))
