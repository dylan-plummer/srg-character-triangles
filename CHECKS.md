# Checks

Each claim in the paper, with the program and the log that support it. Everything was run on 12 December 2026 with
Python 3.12, numpy, scipy, networkx, python-igraph (Bliss, Cliquer), pynauty and OR-Tools CP-SAT 9.15.
The audit and check programs were written from the paper and the notes only. They do not import the generators.
`C/` abbreviates `constructions/`.

## The graphs (Sections 5–8, Theorem 1.1)

| claim | check | log |
|---|---|---|
| Every witness is strongly regular with the stated parameters (all pairs) | `C/*/verify.py` (standard library) | `C/*/verification.txt`, `checks/verify_all.log` |
| Every witness satisfies the matrix identity; automorphism group orders | `C/*/crosscheck.py` | `C/*/crosscheck.txt` |
| Graph A of each construction equals the graph defined by the tables printed in the paper | `C/*/audit/rebuild.py` (own parser and own adjacency rule) | `C/*/audit/rebuild.log` |
| Character basis: every non-constant component is an isolated character or a triangle, with eigenvalues in {r,s}; counts of Table 1 | `C/srg768_182_20261212/audit/characters.py`, `C/*/audit/rebuild.py` | `characters.log`, `rebuild.log` |
| Random family members are srg and pairwise non-isomorphic (59, 32, 22, 29 graphs); automorphism group orders | `C/*/audit/family.py` (nauty canonical labelings) | `C/*/audit/family.log` |
| Clique numbers in Table 3 | `checks/cliques.py` | `checks/cliques.log` |
| Translation classes in Table 2: ρ, δ, ι and the exact Burnside count of Proposition 4.4 | `checks/translations.py`, `checks/translations_exact.py` | `checks/translations.log`, `checks/translations_exact.log` |
| Every automorphism of every witness preserves the site partition (Section 9) | `checks/aut_sites.py` | `checks/aut_sites.log` |
| A₄ labeling of the 768/182 sites; every transversal triple of sites carries one skeleton triangle | `checks/a4.py` | `checks/verify_all.log` |

## Families (Section 4, Table 2)

| claim | check | log |
|---|---|---|
| Dimensions 169/109, 146/121, 157/121, 122/111 and 232 (four tables) | `checks/ranks.py`: reads entries, rows and skeleton triangles off the witnesses' character-basis matrices and computes the rank over F₂ | `checks/ranks.log` |

## Cliques (Section 10)

| claim | check | log |
|---|---|---|
| Only distance 4 admits two same-parity clique vertices at both ends (Proposition 10.1) | `checks/clique704.py` (labels read from the printed table) | `checks/clique704.log` |

## Screen of the table (Section 11)

| claim | check | log |
|---|---|---|
| Top-bit rows reach only 704/190, 768/177, 768/182 (Proposition 11.4) | `sweep/stageA.py`, `stageA2.py`, `stageC.py`, `stageC2.py`, `stageL.py` | `sweep/stageL.log` (and the other stage logs) |
| Steps 1–3 of the flat-block screen; Table 4 (Section 11.3) | `sweep/stageG.py` (Parseval), `stageH.py` (traces, multiplicity), `stageP.py` (block parity) | `stageG.log`, `stageH.log`, `stageP.log` |
| Step 4 (exact local search, sites of size ≤ 64) | `sweep/stageG2s.py`, `stageH_m56.py` | `stageG2s.log`, `stageH_m56.log` |
| Block degrees per site type | `sweep/blocks576.py` | `sweep/blocks576.log` |
| Proposition 11.6, 960/137: type (1,0) infeasible with its plane cover (presolve on and off), type (0,3) feasible | `sweep/t960b.py` | `sweep/t960b.log` |
| Proposition 11.7, 288: eight planes of PG(4,2) pairwise meeting in a point are unique; stabilizer 168; uncovered points a line | `sweep/t288/skew.py`; independent maximum 8 by `maxplanes.py` | `skew.log`, `maxplanes.log` |
| 288: 640/1408 local sets; no Fano-consistent labeling (240 classes per site; 1344 for site 1, none for site 2 without reduction) | `sweep/t288/setup288.py`, `global288.py`, `check3.py` | `setup288.log`, `global288.log`, `check3.log` |
| Theorem 11.8: exactly five flat 15-sets in F₂⁶ (11780 orbits of 15-subsets of PG(5,2)) | `sweep/flat24/orderly.py`; orbit count independently by Burnside in GAP `checks/burnside15.g` | `sweep/flat24/orderly.log`, `checks/burnside15.log` |
| Theorem 11.8: the 64 sign vectors of each 6-dimensional flat 15-set form one translation orbit (so no flat 15-set spans ≥ 7 dimensions) | `sweep/flat24/signs.py` | `sweep/flat24/signs.log` |
| NL₉(24): two flat 15-sets can meet in ≤ 2 points; single-site models UNKNOWN | `sweep/flat24/nl9site.py` | `site_a.log`, `site_b.log`, `site_a_fix.log` |

The sweep scripts read their inputs from the JSON files written by the previous stage, so they run in the order
A, A′, C, C2, L, G, H, G2s, H_m56, P. The canonical-form keys in `sweep/t288/skew.py` and `sweep/flat24/orderly.py`
use the full canonically relabeled graph with its coloring. They were checked on pairs of equivalent and inequivalent
inputs, because a key made only of the positions of the colored vertices is not invariant.
