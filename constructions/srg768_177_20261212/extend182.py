"""Optional transfer to the older 768/182 template, using its public generator."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import argparse
import importlib.util
import construct as new


def load_old(path):
    spec = importlib.util.spec_from_file_location('degree182',path)
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    return old


def extend(old,seed):
    links = old.template()
    incidences = old.certify(links)
    n = len(links)
    rows = defaultdict(list)
    checks = []
    ids = {k:r for r,k in enumerate(sorted(links))}
    for key,(half,tri) in incidences.items():
        rows[half].append(key)
        rows[tri].append(key)
    for block,keys in rows.items():
        a,b,c = sorted(keys)
        q = sum(1 << ids[k] for k in keys)
        checks.append(q << n)
        if block[0]:
            # a=(i,j), b=(i,k), c=(j,k). S labels must retain the same lift.
            if a[2] in old.SINGLE:
                checks.extend(1 << (n+ids[k]) for k in keys)
            if links[c][0]:
                q ^= 1 << (n+ids[a])
        checks.append(q)
    piv,free = new.kernel(checks,2*n)
    print('degree 182 joint dimension',len(free),'total bits',len(free)+11)
    new.check(0 <= seed < 2**(len(free)+11), 'seed out of range')
    u = sum(1 << j for i,j in enumerate(free) if (seed >> i)&1)
    for j in sorted(piv):
        u |= ((piv[j]&u).bit_count()&1)<<j
    new.check(all((u&r).bit_count()%2 == 0 for r in checks),'parity')
    mask = seed >> len(free)
    out = {}
    for k,(e,q) in links.items():
        i,j,a,b = k
        d = (u>>(n+ids[k]))&1
        e ^= ((mask>>i)^(mask>>j))&1
        q ^= ((u>>ids[k])&1) ^ (((mask>>j)&1)*d)
        out[i,j,a,b+32*d] = (e,q)
    # The earlier generator reads u,v as binary masks in the parity tests.
    old.parameters = lambda _: out
    return old.graph6(0)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--old',type=Path,default=Path(__file__).resolve().parents[1] /
                   'srg768_182_20261212' / 'construct.py')
    p.add_argument('--seed',type=lambda s:int(s,0),default=1<<109)
    p.add_argument('--out',type=Path,default=Path('extended182.g6'))
    args = p.parse_args()
    args.out.write_bytes(extend(load_old(args.old),args.seed))
