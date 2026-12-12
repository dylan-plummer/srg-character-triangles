# Checks

Each claim in the paper, with the program and the log that support it. Everything was run on 12 December 2026 with
Python 3.12, numpy, scipy, networkx, python-igraph (Bliss, Cliquer), pynauty and OR-Tools CP-SAT 9.15.
The audit and check programs were written from the paper and the notes only. They do not import the generators.
`C/` abbreviates `constructions/`.

## The graphs (Sections 5–10, Theorem 1.1)

| claim | check | log |
|---|---|---|
| Every witness is strongly regular with the stated parameters (all pairs) | `C/*/verify.py` (standard library) | `C/*/verification.txt`, `checks/verify_all.log` |
| Every witness satisfies the matrix identity; automorphism group orders | `C/*/crosscheck.py` | `C/*/crosscheck.txt` |
| Graph A of each construction equals the graph defined by the tables printed in the paper | `C/*/audit/rebuild.py` (own parser and own adjacency rule) | `C/*/audit/rebuild.log` |
| Character basis: every non-constant component is an isolated character, a triangle or a signed square, with eigenvalues in {r,s}; counts of Table 1 | `C/srg768_182_20261212/audit/characters.py`, `C/*/audit/rebuild.py`, `C/srg576_225_20261212/audit/structure.py` | `characters.log`, `rebuild.log`, `structure.log` |
| Random family members are srg and pairwise non-isomorphic (59, 32, 22, 29 graphs); automorphism group orders | `C/*/audit/family.py` (nauty canonical labelings) | `C/*/audit/family.log` |
| Section 9: graph A of each 576 construction equals the graph given by the printed formulas (no generator imported); block degrees 24/32 | `C/srg576_250_20261212/audit/rebuild.py`, `C/srg576_225_20261212/audit/rebuild_formulas.py` | `rebuild.log`, `rebuild_formulas.log` |
| Section 9: components 66 triangles + 90 squares + 9 isolated (NL₁₀) and 111 + 54 + 18 (NL₉); NL₉ rook blocks use the two 5-dimensional flat 15-set classes; all automorphisms preserve the sites | `C/srg576_250_20261212/audit/rebuild.py`, `C/srg576_225_20261212/audit/structure.py` | `rebuild.log`, `structure.log` |
| Section 9, NL₈(24): rebuild from the printed data, Q = 24J − 16I, 168 + 12 triangles and 27 isolated characters, one affine plane per frequency (9 distinct); 540 couplings, family dimension 69, translation rank 50, 2^19 classes; 23 members non-isomorphic, \|Aut\| = 16 | `C/srg576_200_20261212/audit/*.py` | `C/srg576_200_20261212/audit/*.log` |
| Section 9: 558 / 549 couplings, affine sign spaces of dimension 204 / 171, translation rank 54 acting freely (2^150 / 2^117 classes); 23 random members each srg and pairwise non-isomorphic, \|Aut\| ∈ {1, 9} | `C/srg576_*/audit/family_signs.py` | `C/srg576_*/audit/family_signs.log` |
| Clique numbers and 4-clique counts in Table 3 | `checks/cliques.py`, `checks/cliques576.py`, `checks/cliques640.py` | `checks/cliques.log`, `checks/cliques576.log`, `checks/cliques640.log` (two runs, one per family, concatenated) |
| Section 10: graph A of each 640 construction equals the graph given by the printed tables (own transcription, no generator imported); components 96 + 6 triangles and 81 squares (640/210), 20 + 90 triangles and 75 squares (640/213); spectra | `C/srg640_*/audit/rebuild.py`; Tables 11–12 are generated from the same data by `paper/gen_tables640.py` | `C/srg640_*/audit/rebuild.log` |
| Section 10: exactly 2^209 and 9·2^207 signings of the fixed support give srgs (per-block enumeration of all sign vectors, joined by the component conditions); closed under site translations | `C/srg640_*/audit_rigidity/count_signings.py` | `count_signings.log` |
| Theorem 11.1: cubic invariance, code ranks 10/60, single-site subcode, 3-space counts, signatures and site recovery (incl. the real 6–7 merge at 640/213), D-preserving maps 2160/1008, support matching, translation rank 60; 20 members each with \|Aut\| = 1 and distinct nauty certificates | `C/srg640_*/audit_rigidity/step*.py` (written independently of the notes' `rigidity.py`; the notes' own programs are kept alongside) | `C/srg640_*/audit_rigidity/step*.log`, `nauty.log` |
| Translation classes in Table 2: ρ, δ, ι and the exact Burnside count of Proposition 4.4 | `checks/translations.py`, `checks/translations_exact.py` | `checks/translations.log`, `checks/translations_exact.log` |
| Every automorphism of every witness preserves the site partition (Section 11) | `checks/aut_sites.py` | `checks/aut_sites.log` |
| A₄ labeling of the 768/182 sites; every transversal triple of sites carries one skeleton triangle | `checks/a4.py` | `checks/verify_all.log` |

## Families (Section 4, Table 2)

| claim | check | log |
|---|---|---|
| Dimensions 169/109, 146/121, 157/121, 122/111 and 232 (four tables) | `checks/ranks.py`: reads entries, rows and skeleton triangles off the witnesses' character-basis matrices and computes the rank over F₂ | `checks/ranks.log` |

## Cliques (Section 12)

| claim | check | log |
|---|---|---|
| Only distance 4 admits two same-parity clique vertices at both ends (Proposition 12.1) | `checks/clique704.py` (labels read from the printed table) | `checks/clique704.log` |
| Proposition 12.3 (no 16-clique in the 640/210 family): argument checked by hand against Table 11 (annihilators of the six planes of D among the vanishing labels at sites 6–9) | proof; clique number 10 of the witnesses | `checks/cliques640.log` |
| Proposition 12.2 (no 16-clique in the NL₉(24) family) | proof uses only the spectrum and the quotient; clique number 9 of the witnesses | `checks/cliques576.log` |

## Screen of the table (Section 13)

| claim | check | log |
|---|---|---|
| Top-bit rows reach only 704/190, 768/177, 768/182 (Proposition 13.4) | `sweep/stageA.py`, `stageA2.py`, `stageC.py`, `stageC2.py`, `stageL.py` | `sweep/stageL.log` (and the other stage logs) |
| Steps 1–3 of the flat-block screen; Table 4 (Section 13.3) | `sweep/stageG.py` (Parseval), `stageH.py` (traces, multiplicity), `stageP.py` (block parity) | `stageG.log`, `stageH.log`, `stageP.log` |
| Step 4 (exact local search, sites of size ≤ 64) | `sweep/stageG2s.py`, `stageH_m56.py` | `stageG2s.log`, `stageH_m56.log` |
| Block degrees per site type | `sweep/blocks576.py` | `sweep/blocks576.log` |
| Proposition 13.6, 960/137: type (1,0) infeasible with its plane cover (presolve on and off), type (0,3) feasible | `sweep/t960b.py` | `sweep/t960b.log` |
| Proposition 13.7, 288: eight planes of PG(4,2) pairwise meeting in a point are unique; stabilizer 168; uncovered points a line | `sweep/t288/skew.py`; independent maximum 8 by `maxplanes.py` | `skew.log`, `maxplanes.log` |
| 288: 640/1408 local sets; no Fano-consistent labeling (240 classes per site; 1344 for site 1, none for site 2 without reduction) | `sweep/t288/setup288.py`, `global288.py`, `check3.py` | `setup288.log`, `global288.log`, `check3.log` |
| Theorem 13.8: exactly five flat 15-sets in F₂⁶ (11780 orbits of 15-subsets of PG(5,2)) | `sweep/flat24/orderly.py`; orbit count independently by Burnside in GAP `checks/burnside15.g` | `sweep/flat24/orderly.log`, `checks/burnside15.log` |
| Theorem 13.8: the 64 sign vectors of each 6-dimensional flat 15-set form one translation orbit (so no flat 15-set spans ≥ 7 dimensions) | `sweep/flat24/signs.py` | `sweep/flat24/signs.log` |
| NL₉(24): two flat 15-sets can meet in ≤ 2 points; single-site models UNKNOWN | `sweep/flat24/nl9site.py` | `site_a.log`, `site_b.log`, `site_a_fix.log` |
| Screen with signed squares (Theorem 3.3(c)); asterisks of Table 4: 576/175 and the 640 rows survive steps 1–3 only with squares | `sweep/squares/stageS.py` | `sweep/squares/stageS.log` |
| K_t components (open question): steps 1–4 for t = 4, 5, 6 | `sweep/kt/stageK.py`, `stageK_local.py` | `sweep/kt/NOTE.md` and logs |

The sweep scripts read their inputs from the JSON files written by the previous stage, so they run in the order
A, A′, C, C2, L, G, H, G2s, H_m56, P. The canonical-form keys in `sweep/t288/skew.py` and `sweep/flat24/orderly.py`
use the full canonically relabeled graph with its coloring. They were checked on pairs of equivalent and inequivalent
inputs, because a key made only of the positions of the colored vertices is not invariant.
