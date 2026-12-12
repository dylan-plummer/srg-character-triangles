# Audit: srg(704,190,54,50) (2026-12-12)

(704,190,54,50) and its complement (704,513,372,378) are open (`?`, comment "pg(19,9,5)?") in `current_table.csv`. The zip matches the folder byte for byte.

| Claim | Check | Result |
|---|---|---|
| Page 1 defines A | `audit/rebuild.py`: own parser of D and the 10-row table, own rule | equals `srg704_190_A.g6` entry for entry |
| srg | M² = 140I + 4M + 50J | pass |
| Page 2 diagonal values | Walsh transform per site | 30 at 0; −10 at {16,32,48}; 6 at the 15 listed labels; −2 elsewhere. The quadratic formula w + 16(ab+ad+cd) + 32(ad+bc) reproduces the 15 labels |
| Triangles | connected components of the character-basis matrix | 55 triangles with diagonal 6, 165 with −2, 33 isolated; all eigenvalues in {14,−10} |
| Page 3 family | read + sampling | same lift and sign calculus as the 768/177 note, and correct. Rank 538 / dimension 122 not recomputed independently. 20 random 132-bit seeds plus A and B: all srg, **22 classes out of 22**, |Aut| 11 for A and 1 for all others |
| No 20-clique | read + computation | correct. Equality in the clique bound forces orthogonality to labels 16, 32 and 48, hence 4 vertices per occupied site, one per high-bit cell (cells are cocliques since D ⊂ [16,63]), so 5 sites. For a pair at distance j, the six labels on one side admit no difference z with bit 16 = 1 and bit 32 = 0 for j = 1, 2, 3, 5 (computed); only j = 4 survives. Five sites pairwise at distance ±4 in Z11 would need a 5-clique in an 11-cycle. Invariant under the family moves (low labels and row grouping fixed). Sampled clique numbers are 8–9 |

No errors found. The statement rules out these graphs as pg(19,9,5) point graphs only. Existence of pg(19,9,5) remains open.
