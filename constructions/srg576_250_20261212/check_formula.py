"""Evaluate the printed formulas directly for A. No dependency on the generator."""
from pathlib import Path
from itertools import product
from verify import decode


def check_A():
    rows = decode(Path(__file__).with_name('srg576_250_A.g6').read_bytes())
    data = ((0,19,22,34,14,37,33,7),
            (0,24,42,7,3,7,59,6),
            (18,7,54,11,8,33,63,37))
    directions = [(1,0),(0,1),(1,1),(1,2)]
    fourth = ((10,1,51,5),(32,5,57,5),(16,4,12,1),(58,4,6,4))
    differences = {5,7,10,12,18,19,21,22,24,26,27,28,29,30,
                   34,38,44,45,46,47,50,54,56,58,60,62}
    values = range(64)
    bits = [[bin(i&j).count('1')%2 for j in values] for i in values]
    for x,y in product(values, repeat=2):
        a,b = bits[x],bits[y]

        def S(u,h,v,k):
            return (-1)**(a[u]+b[v]+a[h]*b[k])

        table = []
        for o,r,s,t,u,h,v,k in data:
            total = 0
            for p,q,w in product((0,1), repeat=3):
                i = o ^ (p*r) ^ (q*s) ^ (w*t)
                j = o ^ (q*r) ^ ((p^q)*s) ^ (w*t)
                total += (-1)**(q*w+a[i]+b[j])
            table.append(4-total+2*S(u,h,v,k)-2*S(u^r,h,v^s,k))
        table.append(4+2*sum((-1 if j==0 else 1)*S(*v) for j,v in enumerate(fourth)))
        for i,j in product(range(3), repeat=2):
            start = 64*(i+3*j)
            row = rows[start+x]
            if ((row >> (start+y))&1) != ((x^y) in differences):
                raise ValueError("Internal block")
            for (di,dj),value in zip(directions, table):
                end = 64*((i+di)%3+3*((j+dj)%3))
                if 8*((row >> (end+y))&1) != value:
                    raise ValueError((start,end,x,y,value))
    print("PASS printed formulas against A, all 9 internal and 36 cross blocks")


if __name__ == '__main__':
    check_A()
