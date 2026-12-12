"""NL_7(24) = srg(576,175,46,56) on sites F_3^2 x F_2^6, Z_3^2-translation-invariant, with a representation ansatz:
the label at c+g coupled to label x at c is rho(g)x, rho: Z_3^2 -> GL(6,2) (module type a + sum b_i V_i).
Blocks: directions h1=(1,0), h2=(0,1) degree 16 (12 couplings, flat 12-set), h3=(1,1) degree 24 with the one square
orbit, h4=(1,2) degree 24 (flat 15-set). Local set D' = {S_R = 6}, R = I u B a signed flat 12-set (9 plus, 3 minus).
Components: negative triangles on A (collinear or not), one positive collinear fixed triangle on a B label,
one signed square (A pair at c -> B pair at c+h3). Everything (labels, signs, square, R) is a variable.
Usage: rep7.py a b1 b2 b3 b4 [time]"""
import sys, itertools
from ortools.sat.python import cp_model
a, b = int(sys.argv[1]), [int(t) for t in sys.argv[2:6]]; TL = float(sys.argv[6]) if len(sys.argv) > 6 else 300
assert a + 2 * sum(b) == 6
G = [(i, j) for i in range(3) for j in range(3) if (i, j) != (0, 0)]
add = lambda g, h: ((g[0] + h[0]) % 3, (g[1] + h[1]) % 3); neg = lambda g: ((-g[0]) % 3, (-g[1]) % 3)
REPS = [(1, 0), (0, 1), (1, 1), (1, 2)]
def cls(g):
    for k, h in enumerate(REPS):
        if g == h: return k, +1
        if g == neg(h): return k, -1
CHI = [lambda x, y: y, lambda x, y: x, lambda x, y: (x + 2 * y) % 3, lambda x, y: (x + y) % 3]   # kernel <h_i>
# module: coordinates 0..a-1 trivial, then pairs for V_i
blocks = []; pos = a
for i in range(4):
    for _ in range(b[i]): blocks.append((i, pos)); pos += 2
def omega(v2, k):   # multiply (c0 + c1 w) by w^k, w^2 = 1 + w
    c0, c1 = v2
    for _ in range(k % 3): c0, c1 = c1, c0 ^ c1
    return c0, c1
def rho(g, x):
    y = x & ((1 << a) - 1)
    for i, p in blocks:
        c = omega(((x >> p) & 1, (x >> (p + 1)) & 1), CHI[i](*g)); y |= (c[0] << p) | (c[1] << (p + 1))
    return y
for g in G:
    for h in G:
        for x in range(64): assert rho(add(g, h), x) == rho(g, rho(h, x))
dot = lambda u, v: bin(u & v).count('1') & 1
L = range(1, 64)
PAIRS = [(g1, g2) for g1, g2 in itertools.combinations(G, 2)]
m = cp_model.CpModel()
cI = {x: m.NewBoolVar('') for x in L}; cA = {x: m.NewBoolVar('') for x in L}; cB = {x: m.NewBoolVar('') for x in L}
for x in L: m.AddExactlyOne([cI[x], cA[x], cB[x]])
yA = {(x, P): m.NewBoolVar('') for x in L for P in PAIRS}
yB = {(x, k): m.NewBoolVar('') for x in L for k in range(4)}
for x in L:
    for k in range(4):
        if rho(REPS[k], x) != x: m.Add(yB[x, k] == 0)
        m.AddImplication(yB[x, k], cB[x])
sqS = {x: m.NewBoolVar('') for x in L}; sqT = {x: m.NewBoolVar('') for x in L}
for x in L:
    m.Add(sum(yA[x, P] for P in PAIRS) + sum(yB[x, k] for k in range(4)) + sqS[x] + sqT[x] + cI[x] == 1)
    m.AddImplication(sqS[x], cA[x]); m.AddImplication(sqT[x], cB[x])
    for P in PAIRS: m.AddImplication(yA[x, P], cA[x])
m.Add(sum(sqS.values()) == 2); m.Add(sum(sqT.values()) == 2)
def pair(g1, g2): return tuple(sorted([g1, g2], key=G.index))
for x in L:
    for (g1, g2) in PAIRS:
        for (u, v) in ((g1, g2), (g2, g1)):
            P2 = pair(neg(u), add(v, neg(u)))
            m.AddImplication(yA[x, (g1, g2)], yA[rho(u, x), P2])
# signs s[k][x]: coupling in block k with source label x (1 = negative); membership mem[k][x]
s = {(k, x): m.NewBoolVar('') for k in range(4) for x in L}
mem = {(k, x): m.NewBoolVar('') for k in range(4) for x in L}
for k in range(4):
    for x in L:
        src = [yA[x, P] for P in PAIRS if REPS[k] in P] + [yB[x, k]]
        m.AddMaxEquality(mem[k, x], src)
        m.AddImplication(yB[x, k], s[k, x].Not())
def edge(xa, g):   # coupling between label xa at c and rho(g)xa at c+g -> (block, source label)
    k, sg = cls(g); return (k, xa) if sg > 0 else (k, rho(g, xa))
for x in L:
    for (g1, g2) in PAIRS:
        e1 = edge(x, g1); e2 = edge(x, g2); e3 = edge(rho(g1, x), add(g2, neg(g1)))
        t = m.NewBoolVar(''); m.AddBoolXOr([s[e1], s[e2], s[e3], t]); m.AddImplication(yA[x, (g1, g2)], t.Not())  # xor = 1
# Walsh flatness
def eint(k, x):
    e = m.NewIntVar(-1, 1, ''); n = m.NewBoolVar(''); m.AddBoolAnd([mem[k, x], s[k, x]]).OnlyEnforceIf(n)
    m.AddBoolOr([mem[k, x].Not(), s[k, x].Not()]).OnlyEnforceIf(n.Not()); m.Add(e == mem[k, x] - 2 * n); return e
E = {(k, x): eint(k, x) for k in range(4) for x in L}
eR = {x: m.NewIntVar(-1, 1, '') for x in L}
for x in L: m.Add(eR[x] == cI[x] - cB[x])
def flat(coef, hi, lo, fix0=None):
    for yv in range(64):
        expr = sum((1 - 2 * dot(x, yv)) * coef[x] for x in L)
        if yv == 0 and fix0 is not None: m.Add(expr == fix0); continue
        bb = m.NewBoolVar(''); m.Add(expr == hi).OnlyEnforceIf(bb); m.Add(expr == lo).OnlyEnforceIf(bb.Not())
flat(eR, 6, -2, fix0=6)
flat({x: E[0, x] for x in L}, 6, -2); flat({x: E[1, x] for x in L}, 6, -2); flat({x: E[3, x] for x in L}, 5, -3)
# block h3: linear part + square eta*2Sq(u,a,v,b), u,a source bits, v,b target bits
ub = [m.NewBoolVar('') for _ in range(6)]; ab = [m.NewBoolVar('') for _ in range(6)]
vb = [m.NewBoolVar('') for _ in range(6)]; bbits = [m.NewBoolVar('') for _ in range(6)]; eta = m.NewBoolVar('')
m.AddBoolOr(ab); m.AddBoolOr(bbits)
def isval(bits, xv, extra=None):
    z = m.NewBoolVar('')
    lits = [bits[i] if (xv >> i) & 1 else bits[i].Not() for i in range(6)]
    m.AddBoolAnd(lits).OnlyEnforceIf(z); m.AddBoolOr([l.Not() for l in lits]).OnlyEnforceIf(z.Not()); return z
uaxor = [m.NewBoolVar('') for _ in range(6)]; vbxor = [m.NewBoolVar('') for _ in range(6)]
for i in range(6): m.AddBoolXOr([ub[i], ab[i], uaxor[i].Not()]); m.AddBoolXOr([vb[i], bbits[i], vbxor[i].Not()])
for x in L:
    m.Add(sqS[x] == 1).OnlyEnforceIf(isval(ub, x)); m.Add(sqS[x] == 1).OnlyEnforceIf(isval(uaxor, x))
    m.Add(sqT[x] == 1).OnlyEnforceIf(isval(vb, x)); m.Add(sqT[x] == 1).OnlyEnforceIf(isval(vbxor, x))
m.AddBoolOr([ub[i] for i in range(6)]); m.AddBoolOr(uaxor); m.AddBoolOr(vb); m.AddBoolOr(vbxor)
def lin(bits, sv):
    sel = [bits[i] for i in range(6) if (sv >> i) & 1]
    if not sel: return None
    z = m.NewBoolVar(''); m.AddBoolXOr(sel + [z.Not()]); return z
Pu = {sv: lin(ub, sv) for sv in range(64)}; Pa = {sv: lin(ab, sv) for sv in range(64)}
Qv = {tv: lin(vb, tv) for tv in range(64)}; Qb = {tv: lin(bbits, tv) for tv in range(64)}
FULL = '--full' in sys.argv
r3 = {x: rho(REPS[2], x) for x in L}
for sv in range(64):
    for tv in (range(64) if FULL else [0]):
        if not FULL: pass
        lits = [eta]
        if Pu[sv] is not None: lits.append(Pu[sv])
        if Qv[tv] is not None: lits.append(Qv[tv])
        if Pa[sv] is not None and Qb[tv] is not None:
            w = m.NewBoolVar(''); m.AddBoolAnd([Pa[sv], Qb[tv]]).OnlyEnforceIf(w); m.AddBoolOr([Pa[sv].Not(), Qb[tv].Not()]).OnlyEnforceIf(w.Not()); lits.append(w)
        sg = m.NewBoolVar(''); m.AddBoolXOr(lits + [sg.Not()])
        expr = sum((1 - 2 * (dot(x, sv) ^ dot(r3[x], tv))) * E[2, x] for x in L) + 2 - 4 * sg
        bb = m.NewBoolVar(''); m.Add(expr == 5).OnlyEnforceIf(bb); m.Add(expr == -3).OnlyEnforceIf(bb.Not())
if not FULL:   # also the x = 0 restriction (t varies, s = 0)
    for tv in range(1, 64):
        lits = [eta] + ([Qv[tv]] if Qv[tv] is not None else [])
        sg = m.NewBoolVar(''); m.AddBoolXOr(lits + [sg.Not()])
        expr = sum((1 - 2 * dot(r3[x], tv)) * E[2, x] for x in L) + 2 - 4 * sg
        bb = m.NewBoolVar(''); m.Add(expr == 5).OnlyEnforceIf(bb); m.Add(expr == -3).OnlyEnforceIf(bb.Not())
sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = TL; sol.parameters.num_workers = 8
st = sol.Solve(m)
print('module a=%d b=%s full=%s:' % (a, b, FULL), sol.StatusName(st), 'time %.1f' % sol.WallTime(), flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    out = {'a': a, 'b': b,
           'I': [x for x in L if sol.Value(cI[x])], 'B': [x for x in L if sol.Value(cB[x])],
           'tri': [(x, P) for (x, P) in yA if sol.Value(yA[x, P])], 'fixB': [(x, k) for (x, k) in yB if sol.Value(yB[x, k])],
           'signs': {f'{k},{x}': sol.Value(s[k, x]) for k in range(4) for x in L if sol.Value(mem[k, x])},
           'square': [sum(sol.Value(v) << i for i, v in enumerate(bs)) for bs in (ub, ab, vb, bbits)] + [sol.Value(eta)]}
    import json; json.dump(out, open('sol_%d_%s%s.json' % (a, ''.join(map(str, b)), '_full' if FULL else ''), 'w'))
    print(out['square'], 'I', out['I'], 'B', out['B'])
