"""Read the two tables directly from construction.tex. No generator import."""
import re
from itertools import combinations
from pathlib import Path
from verify import decode, require

base = Path(__file__).resolve().parent
src = (base / 'construction.tex').read_text()
rows = decode((base / 'srg704_190_A.g6').read_bytes())
body = src.split(r'D=\{',1)[1].split(r'\}',1)[0]
D = set(map(int,re.findall(r'\d+',body)))
tables = re.findall(r'\\midrule(.*?)\\bottomrule',src,re.S)
require(len(tables)==2 and len(D)==30, 'table sizes')
rules = {}
coeff = {}
for row in tables[0].strip().splitlines():
    j,e,*data = map(int,re.findall(r'-?\d+',row))
    rules[j,e] = list(zip(data[::2], data[1::2]))
    for u,v in rules[j,e]:
        for f in (0,1):
            coeff[j,abs(u)^(32*f),v^(32*f)] = (-1)**((u<0)+e*f)
require(len(coeff)==60, 'Walsh terms')

for a,b in combinations(range(704),2):
    i,x = divmod(a,64)
    j,y = divmod(b,64)
    dist = j-i
    if dist>5:
        dist,x,y = 11-dist,y,x
    if dist:
        terms = rules[dist,(x^y)>>5]
        adj = all((((abs(u)&x).bit_count()+(v&y).bit_count())%2)==(u<0)
                  for u,v in terms)
    else:
        adj = (x^y) in D
    require((rows[a]>>b & 1)==adj, f'pair {a},{b}')
print('Page 1 agrees with graph A on all 247456 pairs')

diag = [sum((-1)**((x&u).bit_count()) for x in D) for u in range(64)]
require(diag[0]==30 and all(diag[x]==-10 for x in (16,32,48)), 'local eigenvalues')
def sign(i,u,j,v):
    d = (j-i)%11
    return coeff[d,u,v] if d<=5 else coeff[11-d,v,u]

labels = []
for row in tables[1].strip().splitlines():
    j,k,a,b,c,*_ = map(int,re.findall(r'-?\d+',row))
    mark = re.findall(r'\$(-?\d+),([+-])\$',row)
    for f in (0,1):
        u,v,w = a^(32*f),b^(32*f),c^(32*f)
        labels.extend((u,v,w))
        s = sign(0,u,j,v)*sign(j,v,k,w)*sign(k,w,0,u)
        wanted = (6,'-') if s<0 else (-2,'+')
        require((int(mark[f][0]),mark[f][1])==wanted, 'sign product')
        require(diag[u]==diag[v]==diag[w]==wanted[0], 'diagonals')
require(sorted(labels)==[i for i in range(64) if i%16], 'triangle coverage')
print('Page 2 covers every nonisolated nonconstant character with correct signs')
