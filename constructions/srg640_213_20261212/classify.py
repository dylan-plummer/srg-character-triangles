"""One representative for each isomorphism type on this support.

Run "python3 classify.py 123" to export class 123. With no argument this
checks the 60 pivot bits, a transversal for independent site translations.
"""
from argparse import ArgumentParser
from pathlib import Path

from construct import (BITS, WIDTH, LARGE, FULL, SMALL, blocks, construct, graph6)


def triangle_shifts():
    """Translation equations, one 60-bit row for each of 83 triangle bits."""
    offset = 0
    for (sites,maps),n in zip(LARGE,WIDTH):
        p,q,r = ([v << (6*i) for v in FULL[h][:5]] for i,h in zip(sites,maps))
        if n == 11:
            yield offset, p[4]
            yield offset+1, q[4]
            yield offset+2, r[4]
        else:
            yield offset, p[4]^q[4]
            yield offset+1, p[4]^r[4]
        offset += n
        for t in range(4):
            yield offset-8+t, p[t]^q[t]
            yield offset-4+t, p[t]^r[t]
    for k,(sites,maps,_,_) in enumerate(SMALL):
        p,q,r = ([v << (6*i) for v in h] for i,h in zip(sites,maps))
        for t in range(3):
            yield offset+15*k+t, p[t]^q[t]
            yield offset+15*k+3+t, p[t]^r[t]


def transversal():
    basis = {}
    fix = []
    for pos,v in sorted(triangle_shifts()):
        while v:
            i = v.bit_length()-1
            if i not in basis:
                basis[i] = v
                fix.append(pos)
                break
            v ^= basis[i]
    if len(fix) != 60:
        raise ValueError("Translation rank")
    return fix


def seed_for_class(index):
    if not 0 <= index < (144 << 143):
        raise ValueError("Class index must be in [0, 144 * 2**143)")
    free = sorted(set(range(BITS))-set(transversal()))
    return (index >> 143 << BITS) + sum(((index >> k)&1) << b for k,b in enumerate(free))


def triangle_terms(seed):
    for i,j,c,terms in blocks(seed):
        for u,v,s in terms:
            if sum(x==u for x,y,t in terms)==1:
                yield (u << (6*i))^(v << (6*j)), s


def check_shifts():
    base = list(triangle_terms(0))
    if len(base)!=330:
        raise ValueError("Triangle count")
    rows = list(triangle_shifts())
    for j in range(60):
        seed = sum(((v>>j)&1)<<pos for pos,v in rows)
        if list(triangle_terms(seed)) != [(v,s*(-1)**((v>>j)&1)) for v,s in base]:
            raise ValueError("Translation action mismatch")
    print("PASS translation action on 330 triangle edges for all 60 generators")
    print("Fixed bit positions", *transversal())
    print("Two additional digits in base 12. Free bits", BITS-len(transversal()))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("index", type=lambda s:int(s,0), nargs="?")
    args = parser.parse_args()
    if args.index is None:
        check_shifts()
    else:
        seed = seed_for_class(args.index)
        path = Path(f'class_{args.index:x}.g6')
        path.write_bytes(graph6(construct(seed)))
        print(path, "seed", hex(seed))
