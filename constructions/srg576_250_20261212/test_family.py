"""Check the per-block sign domains, single-bit seeds and mixed seeds with NumPy."""
from collections import Counter
from random import Random

import numpy as np
from construct import BITS, blocks, dot, construct


def require(ok):
    if not ok:
        raise ValueError("Sign or spectrum check failed")


def test():
    chi = np.array([[1-2*dot(i,j) for j in range(64)] for i in range(64)], dtype=np.int16)
    domain = Counter()
    for k, (i,j,c,terms) in enumerate(blocks()):
        line = k//3
        w = 3 if c==3 else 4
        if k<27:
            start = 15*min(line,6)+17*max(line-6,0)
            edge = k%3
            # Fix f_1=0 at the last edge, which leaves f_2 arbitrary.
            indices = [start+(edge==1)*w+t for t in range(w)]
            indices += [start+2*w+3*edge+t for t in range(3)]
        else:
            start = 141+7*(k-27)
            indices = list(range(start,start+7))
        options = 1<<len(indices)
        mats = np.zeros((options,64,64),dtype=np.int16)
        seen = set()
        for r in range(options):
            seed = sum(1<<a for b,a in enumerate(indices) if r>>b&1)
            x,y,d,links = list(blocks(seed))[k]
            require((x,y,d)==(i,j,c))
            mats[r,0,0] = d
            for u,v,h in links:
                require(mats[r,u,v]==0)
                mats[r,u,v] = h
            seen.add(mats[r].tobytes())
        require(len(seen)==options)
        E = chi @ mats @ chi
        require(np.all((E==0)|(E==8)))
        require(np.all(E.sum(1)==64*c) and np.all(E.sum(2)==64*c))
        domain[options] += 1
    print("PASS exhaustive single-block sign choices", dict(domain))
    rng = Random(123456)
    unit_seeds = [1<<i for i in range(BITS)]
    more = [0,(1<<BITS)-1]+[rng.getrandbits(BITS) for _ in range(6)]
    base = np.zeros((576,576),dtype=np.float64)
    for i in range(9):
        rows = list(range(64*i,64*i+64))
        from construct import D
        for u in rows:
            for d in D:
                base[u,u^d] = 1
    Q = np.kron(np.eye(9),chi/8)
    base = Q @ base @ Q.T
    seen = set()
    for seed in unit_seeds+more:
        A = base.copy()
        signs = []
        for i,j,c,terms in blocks(seed):
            A[64*i,64*j] = A[64*j,64*i] = 8*c
            for u,v,h in terms:
                A[64*i+u,64*j+v] = A[64*j+v,64*i+u] = 8*h
                signs.append(h)
        seen.add(tuple(signs))
        # These dyadic products and sums are exact within the double mantissa.
        E = A@A+4*A-140*np.eye(576)
        E[::64,::64] -= 110*64
        require(not E.any())
        if seed in more:
            a = Q.T@A@Q
            require(np.all((a==0)|(a==1)))
            require([int.from_bytes(row.tobytes(),"little")
                     for row in np.packbits(a.astype(np.uint8),axis=1,bitorder="little")]
                    == construct(seed))
    require(len(seen)==len(unit_seeds)+len(more))
    print("PASS spectral identity for all 204 unit seeds, zero, all ones, and six mixed seeds")


if __name__ == "__main__":
    test()
