# Strongly regular graphs with parameters (672, 183, 54, 48)

[Three-page construction and proof](construction.pdf) · [LaTeX source](construction.tex) · [Brouwer's table, orders 651–700](https://aeb.win.tue.nl/graphs/srg/srgtab651-700.html)

The table and the campaign snapshot mark this row with a question mark. Each of the five graphs has 61,488 edges and spectrum 183 (once), 15 (244 times), −9 (427 times). Their complements have parameters (672, 488, 352, 360).

| File | Four-cliques | Minimum through an edge | Automorphism group | Order |
|---|---:|---:|---|---:|
| [A](srg672_183_A.g6) | 4,649,400 | 418 | G | 21 |
| [B](srg672_183_B.g6) | 4,638,648 | 415 | G × C₂ | 42 |
| [C](srg672_183_C.g6) | 4,622,520 | 419 | G | 21 |
| [D](srg672_183_D.g6) | 4,660,152 | 423 | G | 21 |
| [E](srg672_183_E.g6) | 4,653,496 | 411 | trivial | 1 |

Here G is the nonabelian group C₇ ⋊ C₃ in the proof. The four-clique counts distinguish all five examples. None is vertex-transitive.

## Reproduce

Run from this directory with Python 3.10 or later. The following checks use only the standard library.

```sh
python3 verify.py
python3 check_note.py
python3 construct.py --out regenerated
python3 verify.py regenerated/*.g6
python3 construct.py --template A --seed 0x12345 --out regenerated
python3 verify.py regenerated/srg672_183_A_12345.g6
```

- [verify.py](verify.py) reads graph6 directly and checks every degree and all 225,456 unordered pairs in each graph. With no arguments it also checks the five automorphism groups by explicit permutations and color refinement, and requires five distinct four-clique counts. See [results and SHA-256 hashes](verification.txt).
- [check_note.py](check_note.py) extracts the two tables from the LaTeX source, checks all triangle orbits and the spanning tree, and reconstructs A from the character sums for a byte comparison.
- [construct.py](construct.py) uses [tables.txt](tables.txt). Each header names a graph and the three labels in S. Each subsequent row gives d and three consecutive signed pairs. Vertex indices are 32i + x. Examples A through D have seed zero. E uses the seed EXAMPLE_E in template A.
- Optional [crosscheck.py](crosscheck.py) uses NetworkX and NumPy to verify the full matrix equation in 32-bit integers and igraph's Bliss routine for the group orders. See [independent results](crosscheck.txt). Compile the proof with two passes of `pdflatex construction.tex`.

For a fixed template each seed from zero through 2²³² − 1 gives a distinct labeled graph. The bits choose the free sign changes in the binary cycle space on page 3. Only five isomorphism classes are certified here.

## How the construction arose

The eigenvalue gap of 24 suggested retaining the signed triangles of character couplings of magnitude 8 from the 704- and 768-vertex constructions. Changing the site size to 32 lets two independent binary equations supply eight neighbors. A site pair of this type consumes the three nonzero labels of a binary plane.

The quotient on 21 sites requires two larger blocks and 18 smaller ones per site. In the larger blocks the four labels of an affine plane support a signed sum of constant absolute value two. These blocks join the three sites within each group and leave 27 labels for the other 18 sites.

For a fixed site, form a graph on its 18 outside sites. Each of the 27 labels is an edge joining the two other sites of its triangle. The graph is cubic, and the three labels at each vertex must sum to zero. Thus each bit of the 27 labels is a binary cycle. Searching for five cycles with distinct nonzero edge labels led to the table on page 1. Two labels on the short triangle orbits sum to the special point in the omitted plane. Those three labels determine the internal copies of K₈.

The campaign search files are in the sibling workspace directory `../smalltiles_20261212/` (not required for reproduction). The chain was `tiles.py`, `frobenius.py`, `cycles.cpp`, `solution.py`. The first four successful indices were 10, 11, 20 and 45.
