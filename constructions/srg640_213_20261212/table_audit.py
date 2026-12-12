"""Check every number in the four construction tables in construction.tex."""
from pathlib import Path
import re
from construct import LARGE, FULL, SMALL, PETERSEN, D, SITES

def check(ok):
    if not ok:
        raise ValueError("Printed data do not match construct.py")

def rows(data):
    return [tuple(map(int,re.findall(r'\d+',line))) for line in data.splitlines()
            if re.match(r'^\s*(\(\d|\d+&)',line)]

def flat(row):
    for x in row:
        if isinstance(x,int):
            yield x
        else:
            yield from flat(x)

text = Path(__file__).with_name("construction.tex").read_text()
tab = re.findall(r'\\begin\{array\}\{[^}]+\}(.*?)\\end\{array\}', text, re.S)
check(len(tab)>=6)
check(tuple(re.findall(r'\d\d',tab[0]))==SITES)
dtext = text.split(r'D=\{',1)[1].split(r'\}',1)[0]
check(tuple(map(int,re.findall(r'\d+',dtext)))==D)
check(rows(tab[1])==[tuple(flat(row)) for row in LARGE])
check(rows(tab[2])==[(k,*row[:5]) for k,row in enumerate(FULL)])
check(rows(tab[3])==[tuple(flat(row[:3])) for row in SMALL])
check(rows(tab[4])==[tuple(flat((row[0],row[3]))) for row in SMALL])
check(rows(tab[5])==[tuple(flat(row)) for row in PETERSEN])
check([k[5] for k in FULL]==[12,1,1,1,2,2,2])
check(re.findall(r'&(I+)\\',tab[1])==['I','I','II','I','II'])
check(re.findall(r'&([p-s+]+)\\',tab[2])==['ps+qr','pq','pq','pq','pr','pr','pr'])
print("PASS typeset sites, internal connection set and all numerical construction rows")

# Evaluate the equations on page 2 and 3 from their TeX data.
# This part uses no Walsh expansion or graph generator.
from itertools import combinations
from verify import decode
data = decode(Path(__file__).with_name('srg640_213_A.g6').read_bytes())
char = [[(-1)**((x&u).bit_count()) for x in range(64)] for u in range(64)]
edges = list(combinations(range(3),2))
labels = rows(tab[2])

def linear(t,z):
    return (t[0] if z&1 else 0) ^ (t[1] if z&2 else 0) ^ (t[2] if z&4 else 0)

def four(i,z):
    h,a,b,c,d,t = labels[i]
    p,q,r,s = [(z>>k)&1 for k in range(4)]
    return a*p ^ b*q ^ c*r ^ d*s ^ t*((p*s^q*r) if h==0 else (p*q if h<4 else p*r))

def form(e,z,h):
    p,q,r,s = [(z>>k)&1 for k in range(4)]
    forms = ((p*r ^ p*s ^ q*s, p*r ^ q*r ^ q*s, p*q ^ p*s ^ q*r) if h==0 else
             (p*s ^ q*r, p*q ^ r*s, p*s ^ q*r ^ r*s))
    return forms[e] ^ ((p^q) if e==0 else 0)

def three(rho,z,extra):
    p,q,r = [(z>>k)&1 for k in range(3)]
    return ((rho&1)*q*r ^ (rho>>1&1)*p*r ^ (rho>>2)*p*q ^ extra*(q^r))

def S(x,y,u,a,v,b):
    return char[u][x]*char[v][y]*(-1 if char[a][x]==char[b][y]==-1 else 1)

pairs = set()

def test(i,j,fun):
    pair = tuple(sorted([i,j]))
    check(pair not in pairs)
    pairs.add(pair)
    for x in range(64):
        for y in range(64):
            a = fun(x,y)
            check(a==8*(data[64*i+x]>>(64*j+y)&1))
            check(a==8*(data[64*j+y]>>(64*i+x)&1))

for i in range(10):
    test(i,i,lambda x,y: 8*int((x^y) in D))

for row in rows(tab[1]):
    for e,(i,j) in enumerate(edges):
        terms = [(four(row[3+i],z),four(row[3+j],z),(-1)**form(e,z,row[3])) for z in range(16)]
        test(row[i],row[j],lambda x,y:4-sum(s*char[u][x]*char[v][y] for u,v,s in terms))

for k,(row,sq) in enumerate(zip(rows(tab[3]),rows(tab[4]))):
    check(row[:3]==sq[:3])
    for e,(i,j) in enumerate(edges):
        rho = row[12+e]
        extra = (e==0)
        l,r = row[3+3*i:6+3*i],row[3+3*j:6+3*j]
        terms = [(linear(l,z),linear(r,z),(-1)**three(rho,z,extra)) for z in range(8)]
        u,a,v,b = sq[3+4*e:7+4*e]
        h,t,sgn = terms[rho]
        def formula(x,y):
            W = sum(c*char[j][x]*char[m][y] for j,m,c in terms)
            return 4-W+2*S(x,y,u,a,v,b)-2*sgn*S(x,y,u^h,a,v^t,b)
        test(row[i],row[j],formula)

for i,j,a,*cols in rows(tab[5]):
    test(i,j,lambda x,y:2+2*sum(S(x,y,cols[d],a,cols[d+3],cols[d+3]^cols[d+6]) for d in range(3)))
check(len(pairs)==55)
print("PASS direct evaluation against all 409600 entries of graph A")
