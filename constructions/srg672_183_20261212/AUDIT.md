# Audit: srg(672,183,54,48) (2026-12-12)

(672,183,54,48) and its complement (672,488,352,360) are open (`?`) in `current_table.csv`. The zip matches the folder byte for byte.

| Claim | Check | Result |
|---|---|---|
| Page 1 defines A | `audit/rebuild.py`: own parser of the 9-row table; own implementation of G = C7 ⋊ C3, the orientation j = i*d, the four-test rule within groups and the K8 local graph | equals `srg672_183_A.g6` entry for entry; the nine d and their inverses partition the 18 sites outside {0,7,14} |
| srg | M² = 135I + 6M + 48J | pass |
| Page 2 | Walsh transform per site (32 points) | local values 7 on S = {7,11,12}, −1 on the other 28 labels; 217 triangles (21 with diagonal 7, 196 with −1), no isolated characters, all eigenvalues in {15,−9} |
| Block types | read | three-entry rows without a top-bit condition on F₂⁵: two equations, 8 neighbors, couplings 32/4 = 8. Within groups: (1/4)(2 + Σ_{p∈P} ±χ_pχ_p) with odd sign parity, which is 0/1-valued because the four characters of an affine plane have product 1; degree 16, four couplings of size 8 |
| Page 3 sign space | read | even changes per site pair keep three-entry rows even and four-entry blocks odd (still 0/1); 651 − 427 + 8 = 232 is consistent with the stated components (connectivity of the big component taken from the spanning tree, not recomputed) |
| Families | `audit/family.py`: 6 random 232-bit seeds for each of the templates A–D, plus the five witnesses | 29/29 srg, **29 isomorphism classes out of 29**, |Aut| ∈ {1, 2, 21, 42} |

No errors found. This construction is outside Proposition 10.1 of the draft, which assumed codimension-3 rows with the top-bit condition. Theorem 3.2 covers it.
