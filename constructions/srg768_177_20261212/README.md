# Strongly regular graphs with parameters (768, 177, 36, 42)

[Three-page construction and proof](construction.pdf) · [TeX source](construction.tex) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab751-800.html)

The table and the campaign snapshot mark this parameter pair open. Both witnesses have 67,968 edges, spectrum 177 (once), 9 (472 times), −15 (295 times), and complements with parameters (768, 590, 454, 450).

| Graph | Four-cliques | Minimum four-cliques through an edge | Automorphism group order | Labeled family size |
|---|---:|---:|---:|---:|
| [A](srg768_177_A.g6) | 1,218,432 | 74 | 6 | 2^157 |
| [B](srg768_177_B.g6) | 1,246,592 | 81 | 1 | 2^168 |

The four-clique counts prove nonisomorphism. The automorphism orders come from igraph's Bliss implementation. Graph A has commuting symmetries of orders 3 and 2 given by the site rotation on page 1 and simultaneous toggling of the high bit. Graph B was the first example found. It is asymmetric. The two family sizes count distinct labeled graphs within each family. The number of isomorphism classes in either family is unknown.

## Reproduce the result

Run from this folder with Python 3.10 or later. The generator and independent verifier use only the standard library.

```sh
python3 verify.py
python3 construct.py --out regenerated
python3 verify.py regenerated/*.g6
python3 construct.py --template B --seed 0x123456789abcdef --out regenerated
python3 verify.py regenerated/*abcdef.g6
```

[verify.py](verify.py) reads graph6 directly. It checks all 768 degrees and all 294,528 unordered pairs per file and counts four-cliques. The [recorded output](verification.txt) includes SHA-256 hashes. The optional [crosscheck.py](crosscheck.py) uses NetworkX, NumPy and igraph. It checks the full matrix identity in 32-bit integer arithmetic and computes group orders. See [crosscheck.txt](crosscheck.txt).

[construct.py](construct.py) reads [A.txt](A.txt) and [B.txt](B.txt). Each row encodes two sites, the parity bit e, and three consecutive signed pairs of labels. The first label carries the equation sign. Bit 5 of the second label is d, the bit that exchanges the two character lifts. A has 40 rows developed by the site rotation. B has all 120 rows explicitly. Vertex numbers are 64i + x.

A seed of zero recovers the corresponding witness. At fixed e, binary elimination gives 146 free columns for A or 157 for B, numbered by increasing column index. The variables are all q bits followed by all d bits, each in lexicographic order of the quadruples (i,j,u,v) after normalization. The high 11 seed bits are the additional site choices. The program checks the triangle conditions before and after making these changes.

## What transferred from degree 182

Subtracting five from the old quotient diagonal moves both restricted eigenvalues down by five. Their difference stays 24. This suggested keeping the signed character triangles with off-diagonal entries of magnitude 8. The new internal graph has degree 17 and leaves two isolated characters with eigenvalue 9.

At degree 182 a seven-character subspace could be reserved for all edges within a group of three sites. At degree 177 this would force a line of three characters with eigenvalue −7. Their character sum on any one connection vector is at least −1, so its sum over a degree-17 connection set is at least −17. The required −21 is impossible. In detail, a consistent linear matching of those seven characters around the group triangle has linear sign product. The labels with positive product, which need diagonal −7, contain the nonzero part of a two-dimensional kernel or all seven labels.

The way out was to reserve only the high-bit character. The other within-group equations participate in 36 triangles across two groups. The other 84 triangles involve three groups. At each site the twenty rows through that site define a cubic graph on twenty vertices. A local label joins the two rows in which it occurs. Since the three labels of each row sum to zero, each bit of the labels forms a binary cycle. Looking for five such cycles produced the local labels.

The second change is that an edge can exchange the high bits of the two lifted characters. This permits two basis characters to be matched in either order, with the order chosen separately at different edges. Holding e fixed keeps the resulting equations linear over the binary field. A uses direct matches throughout. B uses 108 exchanged matches. The proof gives the checks for both.

The working search is in the sibling campaign folder `cycle177_20261212`. The search used the groups C2 × C2 × C3 for A and A4 for B on the twelve sites before the sign assignments. The search code is unnecessary to reproduce the examples.

## Extension to degree 182

The same lifting idea increases the earlier (768,182,46,42) family from 2^120 to **2^180 labeled graphs**. [An additional witness](extended182.g6) has 3,224,448 four-cliques, distinguishing it from the three original examples (3,226,752, 3,226,752 and 3,225,216). See [verification](extended182.txt).

To see the dimension, use the 324 entries of the previous cross-group table. Label changes by d and sign changes by q, with the old e fixed. Each of the 108 rows has zero sum in each of d and q. For each of the 108 triangles on i < j < k require the sum of d to vanish and the sum of q to equal e(j,k) times d(i,j). On the 24 triangles of the old SINGLE type both lifts have different diagonal entries, so all their d bits must vanish. On either other type the two diagonals agree. These conditions preserve the sign product in both lifts by the calculation on page 3. The system on 648 variables has rank 479, leaving 169 free bits. The 11 site choices with the same q correction as on page 3 give the stated count. The site differences recover the bits since the graph on sites from different groups is connected.

The optional [extend182.py](extend182.py) uses the previous generator in the sibling folder. The archive includes the relevant earlier files there. It loads the previous generator locally without changing its files.

```sh
python3 extend182.py --out extended182.g6
python3 ../srg768_182_20261212/verify.py extended182.g6
```
