# Audit: srg(768,177,36,42) and the 2^180 extension of 768/182 (2026-12-12)

(768,177,36,42) and its complement (768,590,454,450) are open (`?`) in `current_table.csv`.
The zip matches the folder byte for byte, and its bundled 182 `construct.py`/`verify.py` match `../srg768_182_20261212`.

## Checks (scripts and logs in `audit/`)

| Claim | Check | Result |
|---|---|---|
| Page-1 rule + 40-row table give A | `rebuild.py`: own parser of the TeX table, own rule (t(x)+t(y)=e and three equations), own rotation | 120 rows; equals `srg768_177_A.g6` entry for entry |
| B.txt gives B | same rule with right labels v+32d | equals `srg768_177_B.g6` |
| A, B are srg(768,177,36,42) | M² = 135I − 6M + 42J | both pass |
| Page 2 (local characters) | Walsh transform per site | 9 at {16,48}; −7 at {20,24,28} ∪ {33,34,35,36,40,44,49,50,51}, which is exactly the set in the note; 1 elsewhere |
| Character decomposition | connected components of the Walsh-basis matrix | for both A and B: 196 triangles with diagonal 1, 48 with diagonal −7, 24 isolated (labels 16 and 48); every component has eigenvalues in {9,−15} |
| Page 3 lift/sign test | read | correct: going around a triangle from lift f gives exponent LHS + f·Σe. Closure needs Σd = 0. Constant diagonal on S triangles needs d_ab = H(u_a)+H(u_b). Diagonal 1 needs all −8 (eigenvalues −15, 9, 9) and diagonal −7 needs all +8 (9, −15, −15). Label 32 gives within-group triangles with Σe = 1 |
| Site bits | read | Σe is unchanged; Δ(Σq) + Δ(e_jk d_ij) = b_k(d_ij+d_ik+d_jk) = 0 |
| Labeled counts 2^157, 2^168, 2^180 | read + sampling | the recovery argument (d from the high-bit matching, q from the f=0 sign, e from the ratio) is sound. The nullities come from the authors' elimination and were not recomputed independently, but every sampled kernel vector gave an srg |
| Families | `family.py`: 15 random seeds each from A (157 bits), B (168 bits) and extend182 (180 bits), plus the three supplied graphs; numpy srg check + nauty | all 48 srg. Degree 177: **32 classes out of 32**, |Aut| 1 except A (6). Degree 182: **16 out of 16**, all |Aut| = 1, none equal to any of the 43 classes from the earlier 182 sample (59 distinct 182 classes in all) |

## Template reach on 768

With the same quotient Q = aI − 8(I4⊗J3) + 16J (k = a+168, r = a, s = a−24, character triangles with |entry| 8), the table rows are exactly a = 9 (177) and a = 14 (182). No other 768 row has this shape.

The lift (d ≠ 0) breaks the involution x ↦ x+32 present in every member of the original 182 family, so lifted members are typically asymmetric.

No errors found.
