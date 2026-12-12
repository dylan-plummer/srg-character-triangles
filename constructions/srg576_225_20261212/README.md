# SRG(576, 225, 84, 90) from quadratic character labels

[Four-page construction and proof](construction.pdf) · [TeX source](construction.tex) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab551-600.html)

Brouwer's table and the local snapshot marked this row open on 12 December 2026. It is the negative Latin square type row NL₉(24). Its complement has parameters (576, 350, 214, 210). The table separately excludes (576, 225, 28, 126).

| Graph6 | Seed or source | Four-cliques | Nine-cliques | Automorphism group |
|---|---|---:|---:|---|
| [A](srg576_225_A.g6) | 0 | 13,314,528 | 66 | C₃ × C₃ |
| [B](srg576_225_B.g6) | 1 | 13,315,168 | 73 | Trivial |
| [C](srg576_225_C.g6) | 2¹⁷¹ − 1 | 13,316,448 | 54 | Trivial |
| [D](srg576_225_D.g6) | Original discovery | 13,318,752 | 53 | Trivial |

The four-clique counts prove pairwise nonisomorphism. All four graphs have clique number 9. The proof also excludes a 16-clique for every member of the sign family. Hence these graphs cannot be point graphs of pg(15,14,6). The existence of such a geometry remains a separate question.

The family containing A, B and C has **12³ × 2¹⁷¹ distinct labeled graphs**. Its number of isomorphism classes is unknown. D uses a different matching of characters between sites. All four examples are non-vertex-transitive.

## Reproduce

The generator, direct graph6 verifier and formula check require only Python 3.10 or later. Each graph is one headerless graph6 record followed by LF. Vertex 64(i+3j)+x has site (i,j) and local coordinate x. Run these commands from this directory.

```sh
python3 verify.py
python3 check_formula.py
python3 construct.py --out regenerated
(cd regenerated && python3 ../original.py)
python3 verify.py regenerated/*.g6
python3 construct.py --seed 0x576225 --out extra
python3 verify.py extra/*.g6
```

* [verify.py](verify.py) reads graph6 independently and checks simplicity, all degrees and all 165,600 unordered pairs per file. It also counts four-cliques by counting the edges inside the common neighborhood of each edge and dividing the total by six. [Verification and SHA-256 hashes](verification.txt).
* [check_formula.py](check_formula.py) evaluates equations (1) through (3) directly without importing the generator and checks all entries of A. [Output](formula.txt).
* [construct.py](construct.py) produces A, B and C by default. [original.py](original.py) changes the first two directions and writes D.

Additional tests use NumPy, NetworkX, python-igraph and a C++17 compiler.

```sh
python3 crosscheck.py
python3 test_family.py
g++ -O3 -std=c++17 cliques.cpp -o cliques
for f in srg576_225_*.g6; do ./cliques "$f"; done
```

[The matrix check](crosscheck.py) reads the files with NetworkX, verifies the adjacency and complement identities with integer arithmetic, and uses Bliss to determine automorphism orders. It explicitly verifies both generators of the site translations of A. [Output](crosscheck.txt).

[The family test](test_family.py) exhausts the choices on one representative line in each of directions 1 to 3 and one edge in direction 4. It checks inverse transforms for binary entries and verifies triangle and square products. The other lines or edges use the same choices independently. [Output](family.txt).

[The clique counter](cliques.cpp) enumerates every clique in increasing vertex order. [Complete counts and maximum cliques](cliques.txt).

## How the construction was found

In the degree-250 construction, 20 pairs of character labels at a site were used by signed squares. At degree 225 the local graph of degree 17 gives only twelve labels of eigenvalue −7. Each square consumes a pair of those at one end and a pair of eigenvalue 1 at the other. This leaves 37 labels at each site for triangles, split as 15 + 15 + 7.

Two linear spaces of dimension four inside a binary space of dimension six have a nonzero intersection. The two 15-sets therefore cannot both be all the nonzero vectors of such spaces. The solution uses a single quadratic coordinate in each 15-set. The second coordinate function is itself a bent function. Rotating its arguments as the triangle moves between sites lets the three signs multiply correctly while each block retains the required Walsh magnitudes. The signed square packets fill the remaining directions.

The search scripts in the sibling directories `squares225_20261212` and `squares200_20261212` are unnecessary to reproduce the examples. The first successful placement came from `squares200_20261212/flex.py`, using the degree-17 local graph of `squares225_20261212/loc17.py`. The matrix in `squares200_20261212/A.npy` is D. The order-three substitutions used for A came from `rotate.py`.

## Seed convention

The nonnegative seed must be less than 12³ × 2¹⁷¹. The lowest 171 bits are consumed from the least significant bit upward. The three digits of the remaining quotient in base 12 choose the matrices and the exponents in direction 1. The first digit belongs to the line with second site coordinate zero. See `cross_form` and `blocks` for the ordering. Setting every digit and bit to zero gives the formulas on page 1.
