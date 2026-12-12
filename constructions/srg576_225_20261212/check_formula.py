"""Independent evaluation of the three adjacency formulas for A, standard library."""
from itertools import product
from pathlib import Path
from verify import decode


def check():
    rows = decode(Path(__file__).with_name('srg576_225_A.g6').read_bytes())
    D = {5,6,7,9,10,11,13,14,15,32,36,40,44,48,49,50,51}
    dot = [[bin(a&b).count("1")%2 for b in range(64)] for a in range(64)]

    def e1(p,q,r,s):
        return 3*p ^ 12*q ^ 4*r ^ 5*s ^ 20*(r*s)

    def e2(p,q,r,s):
        return 2*p ^ 55*q ^ 59*r ^ 17*s ^ 51*(p*s ^ q*r)

    def e3(p,q,r):
        return 19*p ^ 56*q ^ 14*r

    for x,y in product(range(64),repeat=2):
        a,b = dot[x],dot[y]

        def S(u,h,v,k):
            return (-1)**(a[u]+b[v]+a[h]*b[k])

        m = n = l = 4
        for p,q,r,s in product((0,1),repeat=4):
            m -= (-1)**(p*s+q*r+a[e1(p,q,r,s)]+b[e1(p,q,s,r^s)])
            n -= (-1)**(p*q+p*r+q*r+r*s+a[e2(p,q,r,s)]+b[e2(p,s,q,r)])
        for p,q,r in product((0,1),repeat=3):
            l -= (-1)**(q*r+a[e3(p,q,r)]+b[e3(q,p^q,r)])
        l += 2*S(13,32,20,8)-2*S(30,32,44,8)
        w = 4+2*(-S(33,2,39,8)+S(50,42,52,8)+S(1,40,49,2)+S(18,40,34,10))
        for i,j in product(range(3),repeat=2):
            start = 64*(i+3*j)
            row = rows[start+x]
            if ((row >> (start+y))&1) != ((x^y) in D):
                raise ValueError("Internal block")
            for di,dj,v in [(1,0,m),(0,1,n),(1,1,l),(1,2,w)]:
                end = 64*((i+di)%3+3*((j+dj)%3))
                if 8*((row >> (end+y))&1) != v:
                    raise ValueError((start,end,x,y,v))
    print("PASS all 9 internal blocks and all 36 cross blocks of A")


if __name__ == "__main__":
    check()
