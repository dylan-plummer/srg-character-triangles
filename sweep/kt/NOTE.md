# K_t components (open question 2), 2026-12-12

Setting: Theorem 3.2 with every non-isolated character in a signed K_t switching-equivalent to all -w (diagonal r-w,
eigenvalues r^(t-1) s) or all +w (diagonal s+w, eigenvalues r s^(t-1)); gap r - s = t w; Cayley sites; w-flat blocks.
Each component character has t-1 couplings, at t-1 different sites. Parity: for odd t the number of negative edges of a
component is invariant under switching (C(t,2) for negative, 0 for positive components); for even t no constraint.
Other two-eigenvalue signed complete graphs (regular two-graphs) are not covered.

`stageK.py t`: steps 1-3 (Parseval, quotient traces + multiplicity, parity for odd t) over all open rows, v <= 1300.
`stageK_local.py t`: step 4 (exact local search, value counts, sites <= 64 points) and the integer program again.
Control: t = 3 reproduces the combination set of the original screen exactly.

| t | combinations with site types | pass steps 1-3 | pass step 4 (sites <= 64) |
|---|---|---|---|
| 4 | 14 | 12 | 768/59, 768/295 (and complements) at 64-point sites; 128/256-point ones untested |
| 5 | 30 | 14 | 640/284, 640/315, 832/306 (and complements); the four 320 rows die (no local site) |
| 6 | 58 | 40 | about 30 combinations, many with 8- or 16-point sites (288, 320, 352, 576 rows), 640/243, 768/236, 896/220, 1024/378 |

First structural kill. 288/140/76/60, t = 6, sites of size 8 (n = 36, w = 4): the only site type has |D| = 0, all 7
characters in positive K_6 components, and 35 couplings per site, hence all 35 blocks of degree 4 with one coupling
each (single equations u.x + v.y = q). So every pair of sites lies in exactly one K_6 component: a 2-(36,6,1) design,
i.e. an affine plane of order 6, which does not exist (Tarry). The neighbors 288/123, 288/147, 288/164 at 8-point sites
need instead a partial linear space with 36 points and 36 lines of size 6 (6 per point; non-collinear pairs form a
5-regular graph) -- not yet analyzed.
