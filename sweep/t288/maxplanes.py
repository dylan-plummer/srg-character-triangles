"""Independent check (primal form): maximum number of planes (3-dim subspaces) of F_2^5 that pairwise meet in exactly
one non-zero point and cover every non-zero point at most twice. CP-SAT maximization, also with presolve off."""
import itertools
from ortools.sat.python import cp_model
planes = sorted({frozenset({a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c}) for a, b, c in itertools.combinations(range(1, 32), 3)
                 if len({a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c}) == 7}, key=sorted)
for presolve in (True, False):
    md = cp_model.CpModel(); x = [md.NewBoolVar('') for _ in planes]
    for i, j in itertools.combinations(range(len(planes)), 2):
        if len(planes[i] & planes[j]) != 1: md.AddBoolOr([x[i].Not(), x[j].Not()])
    for p in range(1, 32): md.Add(sum(x[i] for i, P in enumerate(planes) if p in P) <= 2)
    md.Maximize(sum(x))
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 8; sv.parameters.max_time_in_seconds = 600
    if not presolve: sv.parameters.cp_model_presolve = False
    st = sv.StatusName(sv.Solve(md))
    print('planes', len(planes), 'presolve', presolve, st, 'max =', int(sv.ObjectiveValue()), 'bound', int(sv.BestObjectiveBound()), flush=True)
