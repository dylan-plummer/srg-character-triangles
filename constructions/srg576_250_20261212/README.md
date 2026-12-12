# SRG(576, 250, 106, 110) by signed squares and triangles

[Construction and proof](construction.pdf) · [TeX source](construction.tex) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab551-600.html)

The table and the campaign's `current_table.csv` mark this row open as checked on 12 December 2026. The degree-230 graph credited to Golubyatnikov is a different row. The three witnesses here realize the negative Latin square parameters with n = 24 and g = 10. Each has 72,000 edges, spectrum 250 once, 10 with multiplicity 325, and −14 with multiplicity 250. The complements have parameters (576, 325, 184, 182).

| Graph6 | Seed | Four-cliques | Automorphism group |
|---|---:|---:|---|
| [A](srg576_250_A.g6) | 0 | 27,626,976 | C₃ × C₃ |
| [B](srg576_250_B.g6) | 1 | 27,625,952 | Trivial |
| [C](srg576_250_C.g6) | 2²⁰⁴ − 1 | 27,624,672 | Trivial |

The clique counts separate the isomorphism classes. A admits the translations of the nine sites. Bliss gives the full group orders. None of the three examples is vertex-transitive. The family in the proof has **2²⁰⁴ distinct labeled graphs**. Its number of isomorphism classes is unknown.

## Reproduce

Python 3.10 or later is enough for the following commands. Run them in the directory containing this file.

```sh
python3 verify.py
python3 check_formula.py
python3 construct.py --out regenerated
python3 verify.py regenerated/*.g6
python3 construct.py --seed 0x576250 --out extra
python3 verify.py extra/*.g6
```

* [verify.py](verify.py) decodes graph6 independently. It checks all 576 degrees and all 165,600 unordered pairs in each file. For each edge it counts edges in the common neighborhood, then divides the sum by six. [Output and SHA-256 hashes](verification.txt).
* [check_formula.py](check_formula.py) evaluates the two printed formulas for A directly, independently of the generator. [Output](formula.txt).
* [construct.py](construct.py) generates A, B and C by default and accepts any 204-bit seed. Site (i,j) and local vertex x have number 64(i+3j)+x. Each example is one headerless graph6 record with a trailing LF.

Two additional checks are available in the srg environment.

```sh
python3 crosscheck.py
python3 test_family.py
```

[The second decoder](crosscheck.py) uses NetworkX, NumPy and igraph. It checks the adjacency and complement identities with integer arithmetic, computes the group orders and tests the two generators in A. [Output](crosscheck.txt). [The family test](test_family.py) uses NumPy. It exhausts each individual block's sign domain and checks the full spectral identity on 212 seeds. [Output](family.txt). The proof on page 3 covers the whole family.

## How the construction arose

The internal graph on 64 vertices supplies 42 labels with eigenvalue 2 and 20 with eigenvalue −6. A triangle can use three 2-labels, but the mismatch between the two counts made an all-triangle layout difficult. Pairing two 2-labels with two −6-labels via a signed Hadamard matrix uses up all 20 negative labels. Each site now has 22 ordinary labels left. They split as 7 + 7 + 8, exactly two binary planes of seven points and an affine space of eight points. Each of these three sets travels around its own direction in the affine plane of order three.

The critical step is that each character in a square can have both its neighbors at the same other site. The two square terms in formula (1) cancel precisely where the quadratic Walsh sum is nonzero. The fourth direction uses four squares with an odd sign product. Their directions have zero sum of outer products, so this product is fixed for every input. That is how an adjacency matrix emerges from the signed blocks.

For the coordinate convention in the generator, use the label
`o + p*r + q*(r+s) + w*t` at the first site of a line, with binary addition. The other two sites use the same label map precomposed on (p,q,w) with the cyclic change encoded by `basis`. Equivalently start from (p+q,q,w) in the proof and apply T at each step. Each triangle uses one common index in these moving coordinates. The generator consumes seed bits from least significant to most significant.

The original search files are in the sibling directory `split250_20261212`. They are unnecessary to reconstruct the graphs or verify the result.
