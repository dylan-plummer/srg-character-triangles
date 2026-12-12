#!/bin/sh
# Re-run the verification of every witness graph and the independent checks. Run from the repository root.
# Part 1 uses only the Python standard library; part 2 needs numpy, scipy, networkx and python-igraph.
set -e
PY=${PYTHON:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
echo "== Part 1: original verifiers (all pairs of every witness, standard library only)"
for d in srg768_182_20261212 srg768_177_20261212 srg704_190_20261212 srg672_183_20261212; do
  (cd "$ROOT/constructions/$d" && echo "-- $d" && $PY -B verify.py)
done
(cd "$ROOT/constructions/srg768_177_20261212" && $PY -B ../srg768_182_20261212/verify.py extended182.g6)
echo "== Part 2: independent rebuilds from the printed tables, character decompositions, Table 2 ranks, A4 labeling"
(cd "$ROOT/constructions/srg768_182_20261212" && $PY -B audit/rebuild.py construction.tex srg768_182_A.g6 srg768_182_B.g6 srg768_182_C.g6 \
   && $PY -B audit/characters.py A_rebuilt.npy && rm -f A_rebuilt.npy)
(cd "$ROOT/constructions/srg768_177_20261212" && $PY -B audit/rebuild.py && rm -f A177*_rebuilt.npy)
(cd "$ROOT/constructions/srg704_190_20261212" && $PY -B audit/rebuild.py)
(cd "$ROOT/constructions/srg672_183_20261212" && $PY -B audit/rebuild.py)
(cd "$ROOT/checks" && for w in 704 182 177 672; do $PY -B ranks.py $w; done && $PY -B a4.py)
echo "== done"
