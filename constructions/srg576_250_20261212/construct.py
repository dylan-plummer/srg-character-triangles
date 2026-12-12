"""SRG(576,250,106,110) from 9 binary spaces and signed squares.

Pure Python. Each 204-bit seed sets coefficients in the formulas in construction.pdf.
Vertex 64*(i+3*j)+x represents ((i,j),x), with x in F_2^6.
"""
import argparse
from pathlib import Path

D = {5,7,10,12,18,19,21,22,24,26,27,28,29,30,34,38,44,45,46,47,50,54,56,58,60,62}
# direction, offset o, r, s, t, outgoing pair (u,a), incoming pair (v,b)
DATA = [
    ((1,0), 0,19,22,34, 14,37,33,7),
    ((0,1), 0,24,42, 7,  3, 7,59,6),
    ((1,1),18, 7,54,11,  8,33,63,37),
]
# u,a,v,b for direction (1,2)
LAST = [(10,1,51,5), (32,5,57,5), (16,4,12,1), (58,4,6,4)]
N = 576
BITS = 204
EXAMPLES = {"A": 0, "B": 1, "C": (1<<BITS)-1}
V = range(64)


def dot(x, y):
    return (x & y).bit_count() & 1


def square(u, a, v, b, phase):
    """List the four signed Walsh terms of a square.

    Phase is the three-bit encoding of the constant, left and right
    linear coefficients of the exponent in physical coordinates.
    """
    return [(u ^ (a*i), v ^ (b*j),
             (-1)**((phase&1) ^ ((i ^ (phase>>1 & 1)) & (j ^ (phase>>2 & 1)))))
            for i in range(2) for j in range(2)]


def site(p):
    return (p[0]%3) + 3*(p[1]%3)


def blocks(seed=0):
    """Yield source, target, constant coefficient, nonconstant coefficients."""
    if not 0 <= seed < 2**BITS:
        raise ValueError("Seed outside the 204-bit range")
    consumed = 0

    def read(n):
        nonlocal consumed
        v = (seed >> consumed) & ((1<<n)-1)
        consumed += n
        return v

    for (dx,dy),o,r,s,t,u,a,v,b in DATA:
        basis = [(r,r^s), (s,r), (r^s,s)]

        def label(k, w):
            x,y = basis[k%3]
            return o ^ (x*(w&1)) ^ (y*(w>>1&1)) ^ (t*(w>>2))

        for line in range(3):
            points = [site((k*dx, line+k*dy) if dx else (line,k)) for k in range(3)]
            # Three linear forms summing to zero. For affine supports
            # also use three constants summing to zero.
            f, g = read(4 if o else 3), read(4 if o else 3)
            for k, ell in enumerate((f,g,f^g)):
                terms = []
                for w in range(0 if o else 1, 8):
                    q = dot(w,(2,1,3)[k]) * (w>>2)
                    sign = -(-1)**(q ^ dot(ell,w|8))
                    terms.append((label(k,w),label(k+1,w),sign))
                phase = read(3)
                terms += square(u,a,v,b,phase)
                terms += square(u^r,a,v^s,b,phase ^ 1 ^ dot(ell,(1,2,3)[k]))
                yield points[k], points[(k+1)%3], 3+bool(o), terms

    for i in range(9):
        j = site((i%3+1,i//3+2))
        alpha,beta,h = read(2),read(2),read(3)
        # XOR of the four physical exponents is the constant 1.
        a0,a1 = alpha&1,alpha>>1
        b0,b1 = beta&1,beta>>1
        left = [a0,a0,a1,a0^a1]
        right = [b0,b1,b0^b1,b0^b1]
        constants = [1 ^ (h.bit_count()&1), h&1,h>>1&1,h>>2]
        terms = []
        for coords,x,y,z in zip(LAST,left,right,constants):
            terms += square(*coords,z+2*x+4*y)
        yield i,j,4,terms
    if consumed != BITS:
        raise RuntimeError("Wrong number of seed bits")


def construct(seed=0):
    chi = [[1-2*dot(u,x) for x in V] for u in V]
    rows = [0]*N
    for i in range(N):
        for d in D:
            rows[i] |= 1 << (i^d)
    seen = set()
    for i,j,c,terms in blocks(seed):
        key = min(i,j),max(i,j)
        if i == j or key in seen:
            raise ValueError("Invalid site pair")
        seen.add(key)
        for x in V:
            values = [c]*64
            for u,v,h in terms:
                s = h*chi[u][x]
                values = [r+s*t for r,t in zip(values,chi[v])]
            for y,w in enumerate(values):
                if w == 8:
                    rows[64*i+x] |= 1 << (64*j+y)
                    rows[64*j+y] |= 1 << (64*i+x)
                elif w != 0:
                    raise ValueError((i,j,x,y,w))
    if len(seen)!=36 or any(r.bit_count()!=250 for r in rows):
        raise ValueError("Invalid degrees")
    return rows


def graph6(rows):
    data = bytearray([126,63,63+N//64,63+N%64])
    h = i = 0
    for v in range(N):
        for u in range(v):
            h = 2*h + (rows[v]>>u & 1)
            i += 1
            if i == 6:
                data.append(h+63)
                h = i = 0
    if i:
        data.append((h<<(6-i))+63)
    return bytes(data)+b'\n'


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed",type=lambda s:int(s,0))
    p.add_argument("--out",type=Path,default=Path("."))
    args = p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    seeds = EXAMPLES if args.seed is None else {f"{args.seed:x}":args.seed}
    for name,value in seeds.items():
        path = args.out / f"srg576_250_{name}.g6"
        path.write_bytes(graph6(construct(value)))
        print(path)
