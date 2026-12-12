# Audit: srg(576,225,84,90) = NL₉(24) (2026-12-12)

(576,225,84,90) and its complement (576,350,214,210) are open in Brouwer's table.

| Claim | Check | Result |
|---|---|---|
| The printed formulas define A | `audit/rebuild_formulas.py`: own implementation of the four block formulas (quadratic labels, signed squares), no generator imported | equals `srg576_225_A.g6` entry for entry; srg(576,225,84,90); block degrees 24, 24, 24, 32 |
| Binary entries in directions 1, 2 | by hand | the exponent is a quadratic form in z whose polar form has Pfaffian 1 for every x, y, so each character sum is ±4 |
| Character basis, sites | `audit/structure.py` on A–D | 111 triangles (diagonal 1 = r − w, product −1), 54 signed squares (diagonals 1, 1, −7, −7), 18 isolated (value 9); \|Aut\| = 9, 1, 1, 1, every automorphism preserves the sites |
| Degree-24 blocks | same script, against `sweep/flat24/asets_F2_6.json` | coupling sets of the rook blocks are the two 5-dimensional flat 15-sets (19 and 15 lines), 18 ordered site pairs each; direction (1,1) blocks couple 11 characters (squares couple some twice) |
| Family | `audit/family_signs.py`: 23 members (seeds 0, 1, 2¹⁷¹−1 and 20 random seeds over all 12³ · 2¹⁷¹) | for a fixed choice of the 12³ forms: 549 couplings, affine span of dimension 171, translations rank 54 and free, so 2¹¹⁷ translation classes; 23/23 srg and pairwise non-isomorphic, \|Aut\| ∈ {1, 9} |
| No 16-clique (no pg(15,14,6)) | proof in the paper (Proposition 11.2), from the spectrum and the quotient; `../../checks/cliques576.py` | ω = 9 for A–D |

No errors found.
