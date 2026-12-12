# Independent sweep of Table 4 (character-triangle template), 2026-12-12

Scope: Theorem 3.2 with rows of Definition 2.3 on F_2^m (w = 2^(m-3)), any number of rows per site pair, a Cayley
graph Cay(F_2^m, D_i) at each site (D_i may differ between sites), non-constant characters isolated or in triangles.
Written independently of the GPT 6.3 Astra search (only the paper's definitions were used).

Key counting fact: a site with rho rows has 3 rho entry ends; each used low label carries exactly two (one triangle per
lift), so 3 rho/2 low labels are used. Hence rho is even, rho <= (2/3)(2^(m-1) - 1) (20 for m = 6), and
k = |D_i| + w rho <= 2^m - 1 + w rho. Isolated characters have local eigenvalue r or s, triangle characters r-w or s+w;
Parseval on D_i then leaves very few site types.

| stage | script | content | result |
|---|---|---|---|
| A | `stageA.py` | uniform sites, quotient traces, multiplicity | only 576/150, 640/153 (+ the 3 realized rows) |
| A' | `stageA2.py` | non-uniform site types, integer model | same rows; 640/153 gains two mixed types |
| C | `stageC.py`, `stageC2.py` | CP-SAT existence of D with the pattern and lift structure | all types of 576/150, 640/153 INFEASIBLE (presolve on and off) |
| L | `stageL.py` | quotient-free: every Parseval-feasible site type, h isolated or in a triangle | **no locally feasible type for any row except 704/190, 768/177, 768/182 (in that degree)** |

Controls: the site types of the three known constructions are found feasible (704: (a_r,b-) = (0,15); 768/177: (2,49);
768/182: (1,12)), matching the actual witnesses.

Conclusion: within this mechanism, the open rows of Brouwer's table that the triangle template can reach are exactly the
three already constructed. The other 26 pairs (both degrees) of Table 4 are excluded: 24 by the degree bound and Parseval alone, 576/150 and
640/153 by the exact local CP-SAT check (640/153 uniform type: a Cayley graph with eigenvalues 9, 1^54, (-7)^9 would be
an srg with lambda = -4).

Not covered: other block types (e.g. rows of other codimension, subspace blocks of other dimension), larger signed
components with non-constant diagonal, non-Cayley local graphs, other fields.

## Addendum (same day): 672/183 and the block-type-free screen

srg(672,183,54,48) (GPT 6.3 Astra; audit in `../srg672_183_20261212/AUDIT.md`) uses blocks outside the scope above:
two-equation rows without a top-bit condition on F_2^5 (w = 2^(m-2) = 8) and four-entry odd-parity blocks within
groups. Theorem 3.2 covers it; Proposition 10.1 of the draft (codimension-3 rows with the top-bit condition) does not.

Block-type-free counting (`stageG.py`): a block of degree delta whose non-constant couplings all have size w has
exactly e = delta (2^m - delta)/w^2 couplings (Parseval on the block). Hence tri_i = sum_j e_ij / 2 at each site.
Combined with local Parseval (`stageG.py`), quotient traces + global multiplicity (`stageH.py`) and exact local
CP-SAT on value counts only (`stageG2s.py`, weaker than the lift-aware model):

- 1328 (row, m) combinations screened over all open rows; 73 have Parseval-feasible site types; 54 pass stage H.
- Sites of size 32 and 64 with the local check (`stageH_m56.log`): only 640/153 and 640/486 die. Live
  (not yet realized): 288/41, 288/42 (both degrees), 448/162 (both), 576/150, 175, 200, 225, 250, 325, 350, 375, 400, 425,
  640/210, 213 (both degrees), 960/126, 137 (both), 1216/162, 165 (both).
- Sites of size 128 and 256: local checks still running (`stageG2s.log`).
This is a target list, not an exclusion: without fixing the block type the screen is weak.

Structured targets: 1216/162, 1216/165 (19 sites, every pair a degree-8 block with 7 couplings: the site triangles form
a 2-(19,3,7) design with 399 blocks and at each site the 63 labels are covered twice by 18 planes of PG(5,2)), and
960/126 (15 sites, same block, 14 isolated characters).

## Addendum 2: targeted sweeps on the flat-block survivors

- **Block parity** (`stageP.py`, paper Cor. 3.6): for w | 2^(m-2) the parity of the number of negative couplings of a
  flat block depends only on its degree (origin parity), and #(triangles with product -1) = sum of block parities mod 2.
  Kills 576/175 (NL7(24)), 640/210, 640/213, 640/153 (m=6), 960/126, 1216/162, 1216/165 and complements.
  Controls: all four constructions pass; every complementary pair gets the same verdict.
- **Degree-2^(m-3) blocks are cosets** (uncertainty-principle equality; paper Lemma 11.3), so couplings are planes.
- **960/137** (`t960b.py`): all blocks degree 8; local type (1,0) with its 14-plane 2-cover INFEASIBLE (presolve on and
  off); type (0,3) feasible, but 15 sites of type (0,3) give 15 negative triangles vs even parity. Excluded.
- **288/41, 288/42** (`t288/`): blocks degree 4 -> planes of PG(4,2) pairwise meeting in a point, no point on three;
  dual = 8 skew lines, no three in a hyperplane: UNIQUE up to GL(5,2) (`skew.py`, confirmed max 8 by `maxplanes.py`),
  stabilizer order 168, uncovered points a line. Every site triple carries one triangle; block linearity <=> the Fano
  planes read at both ends agree (`global288.py`). 1344 consistent labelings of site 1, none of site 2
  (`check3.py`, no symmetry reduction). Excluded.
- **Left**: 448/162; NL_g(24) for g = 6, 8, 9, 10 (576/150, 200, 225, 250); arithmetic-only 640/153 (m=7),
  896/180, 768/236, 1024/378. Paper Table 5.

Pitfall: igraph canonical_permutation returns perm[k] = vertex at canonical position k; the first skew.py used the
inverse convention and merged all classes (1 class per level, false max 6). Verified convention on equivalent inputs.

## Addendum 3: degree-24 flat blocks (`flat24/`)

- A-set = 15 points A with signs eps such that S = sum eps_a chi_a takes only 5 and -3 (g = (3+S)/8 Boolean, Fourier
  +-1/8 on A). `orderly.py`: all 15-subsets of PG(5,2) up to GL(6,2) (11780 orbits; full canonical key, convention
  checked), parity filter from S^2 = 2S+15 (points of A on odd # internal lines; outside points on even # 2-secants),
  exhaustive signs: EXACTLY 5 classes: dim 4 (bent type, 35 lines, 448 sign vectors), dim 5 (19 and 15 lines, 192
  each), dim 6 (11 and 7 lines, 64 each). `asets_F2_6.json`.
- No A-set spans >= 7 dims (`signs.py`): project along t outside A u (A+A) to dim 6; the 64 valid sign vectors of each
  6-dim class are one translation orbit, so any lift is linear.
- Hence every degree-24, w=8 flat block is g o Phi (Phi linear onto F_2^k, k <= 6, g one of the five); with the matching
  property its coupled characters at each site form one of the five A-sets in F_2^6 (row y = 0).
- NL9(24): bent-type only => 84 > 60 intersection contradiction for the |D|=33 type; but two A-sets can meet in <= 2
  points (`nl9site.py --pair 2` OPTIMAL). Exact single-site models: type (a) UNKNOWN 2400 s, type (b) UNKNOWN 2400 s;
  fixed-first-class run (bent class) UNKNOWN 1500 s; the other four classes were not run (stopped).
