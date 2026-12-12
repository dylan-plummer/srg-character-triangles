"""SRG(576,225,84,90) with signed squares and quadratic character labels.

The seed sets three base-12 digits and 171 bits as in construction.pdf.
Vertex 64*(i+3*j)+x represents ((i,j),x), with x in F_2^6.
"""
import argparse
from pathlib import Path

D = {5,6,7,9,10,11,13,14,15,32,36,40,44,48,49,50,51}
LAST = [(33,2,39,8), (50,42,52,8), (1,40,49,2), (18,40,34,10)]
N = 576
BITS = 171
SIZE = (12**3) << BITS
EXAMPLES = {"A":0, "B":1, "C":(1<<BITS)-1}
V = range(64)


def data(h,z):
    """Return the label, the cyclic image of z, the sign bit and the lift bit."""
    p,q,r,s = [(z>>k)&1 for k in range(4)]
    if h==0:
        f = r*s
        return (3*p ^ 12*q ^ 4*r ^ 5*s ^ 20*f,
                p+2*q+4*s+8*(r^s), p*s ^ q*r, f)
    if h==1:
        f = p*s ^ q*r
        return (2*p ^ 55*q ^ 59*r ^ 17*s ^ 51*f,
                p+2*s+4*q+8*r, p*q ^ p*r ^ q*r ^ r*s, f)
    return 19*p ^ 56*q ^ 14*r, q+2*(p^q)+4*r, q*r, 0

def dot(x, y):
    return (x & y).bit_count() & 1


def cross_form(digit, k, z):
    """Use B_k = P U^((sign-1)*k) with P in GL(2,2) and sign equal to +1 or -1."""
    col0,col1 = [(2,1),(1,2),(1,3),(2,3),(3,1),(3,2)][digit//2]
    v = z>>2
    # U acts by (r,s) -> (s,r+s), so U^(-2) = U.
    if digit%2:
        for _ in range(k):
            v = (0,2,3,1)[v]
    return dot(z&3,(col0*(v&1)) ^ (col1*(v>>1)))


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
    if not 0 <= seed < SIZE:
        raise ValueError("Seed must be in [0, 12**3 * 2**171)")
    consumed = 0

    def read(n):
        nonlocal consumed
        v = (seed >> consumed) & ((1<<n)-1)
        consumed += n
        return v

    for h,(dx,dy) in enumerate([(1,0),(0,1),(1,1)]):
        n = 4 if h<2 else 3
        for line in range(3):
            sites = [site((k*dx,line+k*dy) if dx else (line,k)) for k in range(3)]
            # A vertex potential is applied to both incident signs on a triangle.
            # The first potential has its linear part fixed at zero.
            lift = ([0,read(1),read(1)] if h==0 else
                    [read(1) for _ in range(3)] if h==1 else [0,0,0])
            lin = [0,read(n),read(n)]

            def potential(i,z):
                return dot(z,lin[i]) ^ (lift[i]*data(h,z)[3])

            for i in range(3):
                j = (i+1)%3
                terms = []
                for z in range(1,1<<n):
                    x,t,q,_ = data(h,z)
                    if h==0:
                        q = cross_form(((seed>>BITS)//12**line)%12,i,z)
                    y = data(h,t)[0]
                    terms.append((x,y,-(-1)**(q ^ potential(i,z) ^ potential(j,t))))
                if h==2:
                    b = read(3)
                    e = potential(i,1) ^ potential(j,2)
                    terms += square(13,32,20,8,b)
                    terms += square(30,32,44,8,b^1^e)
                yield sites[i],sites[j],3,terms

    for i in range(9):
        j = site((i%3+1,i//3+2))
        x,y,c = read(2),read(2),read(3)
        a,b = x&1,x>>1
        s,t = y&1,y>>1
        left = [a,a,b,a^b]
        right = [s,t,s^t,s^t]
        signs = [1^(c.bit_count()&1),c&1,c>>1&1,c>>2]
        terms = []
        for args,u,v,q in zip(LAST,left,right,signs):
            terms += square(*args,q+2*u+4*v)
        yield i,j,4,terms
    if consumed != BITS:
        raise RuntimeError("Wrong number of seed bits")


def construct(seed=0, custom=None):
    chi = [[1-2*dot(u,x) for x in V] for u in V]
    rows = [0]*N
    for i in range(N):
        for d in D:
            rows[i] |= 1 << (i^d)
    seen = set()
    for i,j,c,terms in (blocks(seed) if custom is None else custom):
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
    if len(seen)!=36 or any(r.bit_count()!=225 for r in rows):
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
        path = args.out / f"srg576_225_{name}.g6"
        path.write_bytes(graph6(construct(value)))
        print(path)
