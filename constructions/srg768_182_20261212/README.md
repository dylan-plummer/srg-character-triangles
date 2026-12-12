# Strongly regular graphs with parameters (768, 182, 46, 42)

[Construction and proof](construction.pdf) · [LaTeX source](construction.tex) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab751-800.html)

The table and the campaign's December 9 snapshot mark this row with a question mark.
Each example has 69,888 edges and spectrum 182 (once), 14 (312 times), −10 (455 times).
The complements have parameters (768, 585, 444, 450).

| Graph | Minimum four-cliques through an edge | Four-cliques | Automorphism group order |
|---|---:|---:|---:|
| [A](srg768_182_A.g6) | 240 | 3,226,752 | 6 |
| [B](srg768_182_B.g6) | 242 | 3,226,752 | 2 |
| [C](srg768_182_C.g6) | 243 | 3,225,216 | 2 |

The three distinct minima certify pairwise nonisomorphism. The group orders were computed with Bliss through igraph. In particular none of the three is vertex-transitive. All have the involution that flips the high bit of the local coordinate everywhere. In A it commutes with the order-three permutation on page 1 of the proof.

## Reproduce

Run with Python 3.10 or later from this folder. The first two scripts use only the standard library.

```sh
python3 verify.py
python3 construct.py --out regenerated
python3 verify.py regenerated/*.g6
python3 construct.py --seed 0x123456789abcdef --out regenerated
python3 verify.py regenerated/*abcdef.g6
```

The verifier reads graph6 independently of the generator, checks every degree and every unordered pair and counts four-cliques through each edge. Its recorded output includes SHA-256 hashes in [verification.txt](verification.txt). The optional `python3 crosscheck.py` uses NetworkX, NumPy and igraph to check the matrix identity and compute group orders. See [crosscheck.txt](crosscheck.txt).

Each seed from 0 through 2^120 − 1 gives a different labeled graph. Only the displayed lower bound of three isomorphism classes is claimed. The low 109 bits control cycles in a cubic bipartite graph. The high 11 choose swaps of the two halves in the adjacency rule. The short cycle taking A to B is bit 30. Example C is the first graph found in the search.

## How the construction arose

The key reduction was to match Walsh characters independently between twelve copies of the binary six-space. For each cross-group pair, two cosets of codimension three give degree 16. They occupy opposite parities in one coordinate. This makes their pure parity coefficients cancel. All their other nonconstant coefficients have magnitude 8. The required eigenvalue gap is 24, so a signed triangle with these coefficients gives precisely the right gap.

The local graph of degree 22 had to leave two isolated nonconstant characters. Giving them opposite eigenvalues 14 and −10 led to a simple local graph in four binary coordinate blocks. Among the 27 remaining pairs of characters per site, six pairs have one 6 on the diagonal, three have two, and eighteen have none. This small partition was the useful change in the search.

The sites can be indexed by the elements of the alternating group A4, viewed as the semidirect product of the Klein four-group by a cyclic group of order three. Before assigning signs, the incidence pattern used one triangle per triple of sites in distinct groups. At one site the nine outside sites each split into two triples of incident labels. This gives a cubic graph with 18 vertices and 27 edges. Each of the five label bits must sum to zero at every vertex, so each bit is a binary cycle. A search for these cycles produced the labels in the proof. The two sign systems then reduced to linear equations over the binary field. The order-three symmetry suffices to present example A compactly.

The working search files are in the sibling directory `../twelve64_20261212/` in the campaign workspace. The relevant chain is `splits.py`, `cy3.cpp`, `finish.py`, `simplify.py`, `blocks.py`. The proof, generator and independent checks are self-contained here.
