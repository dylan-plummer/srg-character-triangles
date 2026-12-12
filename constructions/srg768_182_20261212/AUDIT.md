# Audit: srg(768,182,46,42) (2026-12-12)

The row is open (`?`) in `current_table.csv`, together with its complement (768,585,444,450).

## Checks (scripts and logs in `audit/`)

| Claim | Check | Result |
|---|---|---|
| The page-1 rule defines graph A | `rebuild.py`: own parser of the table in `construction.tex` plus own implementation of the rule (does not import `construct.py`) | equals `srg768_182_A.g6` entry for entry |
| A, B, C are srg(768,182,46,42) | A² = 140I + 4A + 42J (numpy); spectrum | all three: 182¹ 14³¹² (−10)⁴⁵⁵ |
| Section 2 proof | `characters.py`: Walsh transform per site of A | within-site values and the closed formula match for all 63 labels; cross entries all ±8; 16 and 48 isolated; H labels give within-group triangles on equal labels; each other character lies in exactly one triangle with constant diagonal; sign product negative ⇔ diagonal 6; census 48 triangles with diagonal 6 and 168 with −2 (= 2 × 108); quotient spectrum 182, 14⁸, (−10)³ |
| Proof logic | read | correct: a 3×3 block with diagonal d and off-diagonal entries all −8 (resp. +8) has eigenvalues d−16, d+8, d+8 (resp. d+16, d−8, d−8), which is {−10,14} for d = 6 (resp. d = −2). The sign bookkeeping (8(−1)^(q+ef)) matches the table sums |
| 2^120 labeled graphs | read | the argument (q recovered from the f=0 coefficient, e from the f=1/f=0 ratio; cycle space dim 324−216+1 = 109; 11 site bits act faithfully) is sound |
| Family members are srg | `family.py`: 40 random 120-bit seeds via `construct.py`, checked with numpy | 40/40 srg |
| Isomorphism classes | nauty canonical forms of A, B, C + 40 random members | **43 distinct classes out of 43**; |Aut| = 6 for A, 2 for the other 42 |
| Four-clique invariants | recomputed per edge | A 240 (6 edges), B 242 (2), C 243 (4), totals as in README |

No errors found. Minor presentation points: the proof should say explicitly that all labels in the table lie in Ω (true; it is what makes the H and {16,48} characters decouple), and that within one site pair the six ordered label pairs are distinct.

## Novelty

It is not in the 12-09 table snapshot, and no campaign note mentions the row. The note states only "at least three isomorphism classes". The random sample supports a much stronger claim (43 out of 43). A fiber-recovery lemma, like the one in srg405, could turn 2^120 into an explicit lower bound.
