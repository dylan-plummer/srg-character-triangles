"""Write tables640.tex: the data of the two 640 constructions, taken from the independent rebuild scripts
(constructions/srg640_*/audit/rebuild.py), which reproduce graph A of each note exactly."""
import ast, re
import os
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'constructions') + '/'
def data(path):
    src = open(path).read(); out = {}
    for name in ('H4', 'T4', 'T3', 'PE', 'MASKS'):
        m = re.search(r'^' + name + r' = ', src, re.M)
        if not m: continue
        i = m.end(); depth = 0; j = i
        while True:
            c = src[j]
            if c in '[{(': depth += 1
            elif c in ']})': depth -= 1
            j += 1
            if depth == 0: break
        out[name] = ast.literal_eval(src[i:j])
    return out
tup = lambda t: '(' + ','.join(map(str, t)) + ')'
M = {'psqr': '$ps+qr$', 'pq': '$pq$', 'pr': '$pr$'}
def tables(tag, d, masks_note):
    L = []
    L.append(r'\begin{tabular}{cc}' '\n' r'\begin{tabular}[t]{ccc}' '\n' r'\toprule' '\n' r'$(i,j,k)$ & $(h_i,h_j,h_k)$ & masks\\' '\n' r'\midrule')
    for row in d['T4']:
        sites, hs = row[0], row[1]; ty = row[2] if len(row) > 2 else None
        mk = d['MASKS'][ty] if ty else (26, 22, 12)
        L.append(rf'${tup(sites)}$ & ${tup(hs)}$ & ${tup(mk)}$\\')
    L.append(r'\bottomrule' '\n' r'\end{tabular}' '\n' r'&' '\n' r'\begin{tabular}[t]{cccc}' '\n' r'\toprule' '\n' r'$h$ & $L$ & $t$ & $m$\\' '\n' r'\midrule')
    for h, (Lc, t, m) in sorted(d['H4'].items()):
        L.append(rf'${h}$ & ${tup(Lc)}$ & ${t}$ & {M[m]}\\')
    L.append(r'\bottomrule' '\n' r'\end{tabular}' '\n' r'\end{tabular}' '\n\n' r'\medskip' '\n')
    L.append(r'{\scriptsize\setlength{\tabcolsep}{2pt}\begin{tabular}{cccccccc}' '\n' r'\toprule' '\n'
             r'$(i,j,k)$ & $L_i$ & $L_j$ & $L_k$ & $(\rho_{ij},\rho_{ik},\rho_{jk})$ & $ij$ & $ik$ & $jk$\\' '\n' r'\midrule')
    for (sites, Li, Lj, Lk, rhos, args) in d['T3']:
        L.append(rf'${tup(sites)}$ & ${tup(Li)}$ & ${tup(Lj)}$ & ${tup(Lk)}$ & ${tup(rhos)}$ & ' + ' & '.join(f'${tup(a)}$' for a in args) + r'\\')
    L.append(r'\bottomrule' '\n' r'\end{tabular}}' '\n\n' r'\medskip' '\n')
    L.append(r'{\footnotesize\begin{tabular}{ccccc}' '\n' r'\toprule' '\n' r'$(i,j)$ & $a$ & $U$ & $X$ & $Y$\\' '\n' r'\midrule')
    for (ij, a, U, X, Y) in d['PE']:
        L.append(rf'${tup(ij)}$ & ${a}$ & ${tup(U)}$ & ${tup(X)}$ & ${tup(Y)}$\\')
    L.append(r'\bottomrule' '\n' r'\end{tabular}}')
    return '\n'.join(L)
d210 = data(W + 'srg640_210_20261212/audit/rebuild.py'); d213 = data(W + 'srg640_213_20261212/audit/rebuild.py')
open('tables640_210.tex', 'w').write(tables('210', d210, None) + '\n')
open('tables640_213.tex', 'w').write(tables('213', d213, None) + '\n')
print({k: len(v) for k, v in d210.items()}, {k: len(v) for k, v in d213.items()})
