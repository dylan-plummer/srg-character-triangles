# Audit: srg(576,250,106,110) = NL₁₀(24) (2026-12-12)

(576,250,106,110) and its complement (576,325,184,182) are open in Brouwer's table.

| Claim | Check | Result |
|---|---|---|
| The formulas (1) and (2) of the note define A | `audit/rebuild.py`: own implementation of the triangle sums and signed squares from the printed parameters, no generator imported | equals `srg576_250_A.g6` entry for entry; srg(576,250,106,110) |
| Character basis | same script: Walsh transform per site and per block | 66 triangles (diagonal 2 = r − w, product −1), 90 signed squares (diagonals 2, 2, −6, −6), 9 isolated characters (value 10); no other components |
| Quotient | read | block degrees 24 (rook directions (1,0), (0,1)) and 32; Q = −6I − 8R + 32J, eigenvalues 250, 10⁴, (−14)⁴ |
| Family | `audit/family_signs.py`: coupling signs of 23 members (seeds 0, 1, 2²⁰⁴−1 and 20 random) | 558 couplings, affine span of dimension 204 (= the note's 141 + 63 bits); site translations map the span to itself, rank 54, free; hence exactly 2¹⁵⁰ translation classes; 23/23 srg and pairwise non-isomorphic, \|Aut\| ∈ {1, 9} |
| Cliques | `../../checks/cliques576.py` | ω = 10 for A, B, C; 4-clique counts as in the note |

No errors found.
