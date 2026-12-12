"""576/225 graph A from explicit formulas (as they will be printed in the preprint), independent of construct.py:
 sites F_3^2 (site (i,j) = i+3j), local D (as in Construction 6.1),
 rook direction h=(1,0): z=(p,q,r,s) in F_2^4\\0, label l0(z)=3p+12q+4r+5s+20rs (xor), tau0(z)=(p,q,s,r+s), sigma0=ps+qr;
 rook direction h=(0,1): l1(z)=2p+55q+59r+17s+51(ps+qr), tau1(z)=(p,s,q,r), sigma1=pq+pr+qr+rs;
 block i->i+h = (1/8)(3 - sum_z (-1)^sigma(z) chi_{l(z)}(x) chi_{l(tau z)}(y));
 diagonal h=(1,1): z=(p,q,r) in F_2^3\\0, l2(z)=19p+56q+14r, tau2(z)=(q,p+q,r), sigma2=qr;
 block = (1/8)(3 - sum_z (-1)^sigma chi chi + 2Sq(13,32,20,8) - 2Sq(30,32,44,8));
 diagonal h=(1,2): block = (1/8)(4 + 2 sum_j (-1)^[j=1] Sq(u_j,a_j,v_j,b_j)) with
   (u,a,v,b) = (33,2,39,8), (50,42,52,8), (1,40,49,2), (18,40,34,10);
 2Sq(u,a,v,b) = sum_{al,be} (-1)^{al be} chi_{u+al a}(x) chi_{v+be b}(y)."""
import numpy as np, networkx as nx
D = {5,6,7,9,10,11,13,14,15,32,36,40,44,48,49,50,51}
dot = lambda a, x: bin(a & x).count('1') & 1
chi = lambda a, x: -1 if dot(a, x) else 1
def l0(z): p,q,r,s = z; return (3*p) ^ (12*q) ^ (4*r) ^ (5*s) ^ (20*(r&s))
def t0(z): p,q,r,s = z; return (p,q,s,r^s)
def g0(z): p,q,r,s = z; return (p&s) ^ (q&r)
def l1(z): p,q,r,s = z; return (2*p) ^ (55*q) ^ (59*r) ^ (17*s) ^ (51*((p&s)^(q&r)))
def t1(z): p,q,r,s = z; return (p,s,q,r)
def g1(z): p,q,r,s = z; return (p&q) ^ (p&r) ^ (q&r) ^ (r&s)
def l2(z): p,q,r = z; return (19*p) ^ (56*q) ^ (14*r)
def t2(z): p,q,r = z; return (q,p^q,r)
def g2(z): p,q,r = z; return q&r
def sq2(u,a,v,b,x,y): return sum((-1)**(al*be) * chi(u ^ (a*al), x) * chi(v ^ (b*be), y) for al in (0,1) for be in (0,1))
Z4 = [(p,q,r,s) for p in (0,1) for q in (0,1) for r in (0,1) for s in (0,1)][1:]
Z3 = [(p,q,r) for p in (0,1) for q in (0,1) for r in (0,1)][1:]
LAST = [(33,2,39,8), (50,42,52,8), (1,40,49,2), (18,40,34,10)]
def blk(f):
    B = np.zeros((64,64), int)
    for x in range(64):
        for y in range(64):
            v = f(x,y); assert v % 8 == 0 and v // 8 in (0,1), v; B[x,y] = v // 8
    return B
B0 = blk(lambda x,y: 3 - sum((-1)**g0(z)*chi(l0(z),x)*chi(l0(t0(z)),y) for z in Z4))
B1 = blk(lambda x,y: 3 - sum((-1)**g1(z)*chi(l1(z),x)*chi(l1(t1(z)),y) for z in Z4))
B2 = blk(lambda x,y: 3 - sum((-1)**g2(z)*chi(l2(z),x)*chi(l2(t2(z)),y) for z in Z3) + sq2(13,32,20,8,x,y) - sq2(30,32,44,8,x,y))
B3 = blk(lambda x,y: 4 + sum((-1 if j == 0 else 1)*sq2(*LAST[j],x,y) for j in range(4)))
site = lambda i, j: (i % 3) + 3 * (j % 3)
A = np.zeros((576,576), int)
for i in range(3):
    for j in range(3):
        s0 = site(i,j)
        for x in range(64):
            for y in range(64):
                if x != y and (x ^ y) in D: A[64*s0+x, 64*s0+y] = 1
        for (dx,dy), B in (((1,0),B0), ((0,1),B1), ((1,1),B2), ((1,2),B3)):
            s1 = site(i+dx, j+dy)
            A[64*s0:64*s0+64, 64*s1:64*s1+64] = B; A[64*s1:64*s1+64, 64*s0:64*s0+64] = B.T
S = nx.to_numpy_array(nx.from_graph6_bytes(open('srg576_225_A.g6','rb').read().strip()), nodelist=range(576), dtype=int)
I = np.eye(576, dtype=int)
print('formulas == A.g6:', np.array_equal(A, S), ' srg(576,225,84,90):', np.array_equal(A @ A, 225*I + 84*A + 90*(1-I-A)))
print('block degrees:', [int(B.sum(1)[0]) for B in (B0,B1,B2,B3)])
