"""Stage C for every site type occurring in a stage-A' distribution of a not-yet-realized row (same model as stageC.py)."""
import json, importlib.util, sys
spec = importlib.util.spec_from_file_location('sc', 'stageC.py')
src = open('stageC.py').read().split('res = []')[0]   # reuse solve() without running the uniform loop
ns = {}; exec(src, ns)
A2 = json.load(open('stageA2.json'))
realized = {(704, 190), (768, 177), (768, 182)}
for R in A2:
    if not R['types'] or tuple(R['row'][:2]) in realized: continue
    T = dict(m=R['m'], w=R['w'], r=R['r'], s=R['s'], v=R['row'][0], k=R['row'][1], lam=R['row'][2], mu=R['row'][3])
    for t in R['types']:
        c = dict(sigma=t['sigma'], rho=t['rho'], k0=t['k0'])
        st, D, U, tm = ns['solve'](T, c, (t['a_r'], t['bm']))
        if st == 'INFEASIBLE':
            st2 = ns['solve'](T, c, (t['a_r'], t['bm']), presolve=False)[0]; st += '' if st2 == 'INFEASIBLE' else '/' + st2
        print(f"srg{tuple(R['row'])} type (sigma,rho,k0,a_r,b-)={(t['sigma'], t['rho'], t['k0'], t['a_r'], t['bm'])}: {st} {tm}s D={D}", flush=True)
