# Audit: srg(576,200,64,72) = NL₈(24) (2026-12-12)

(576,200,64,72) and its complement (576,375,246,240) are open in Brouwer's table. The zip matches the folder file for file.

| Claim | Check | Result |
|---|---|---|
| The printed data (X, Y, q, rule W_f(x+y) = −4) define A | `audit/rebuild.py`: own implementation, no generator imported | equals `srg576_200_A.g6` entry for entry; srg(576,200,64,72) |
| Quotient and character basis | same script | Q = 24J − 16I (eigenvalues 200, (−16)⁸); 168 triangles (diagonal 0 = r − w, product −1), 12 triangles at frequency u = 4 (diagonal −8 = s + w, product +1), 27 isolated characters (u = 0, value 8); no squares; spectrum 200, 8³⁷⁵, (−16)²⁰⁰ |
| Planes | same script | for every frequency u ≠ 0 the 12 site triples of its triangles cover each pair of sites once (an affine plane of order 3); 9 distinct planes, used 1,1,1,1,1,1,3,3,3 times |
| Family | `audit/family_signs.py` (construct.py used only to generate members) | 540 couplings; coupling signs span an affine space of dimension 69; site translations stay in it, rank 50, simultaneous x-translations act trivially, so 2¹⁹ translation classes; 23 members (indices 0, 1, 2⁶⁹ − 1 and 20 random) srg and pairwise non-isomorphic, all with \|Aut\| = 16 |
| Cliques | `audit/cliques.py` | ω = 8 for A–D; 4-clique counts as in the note |

No errors found.
