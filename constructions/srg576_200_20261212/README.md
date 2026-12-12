# An SRG(576, 200, 64, 72) from nine affine planes

[Three-page proof and numerical certificate](construction.pdf) · [Source](construction.tex) · [Graph A](srg576_200_A.g6) · [Graph B](srg576_200_B.g6) · [Graph C](srg576_200_C.g6) · [Graph D](srg576_200_D.g6)

This realizes negative Latin square type NL₈(24). Its complement has parameters (576,375,246,240). [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab551-600.html) marked the pair open when checked on 12 December 2026, as did the repository snapshot. No prior construction surfaced in the parameter searches. This is evidence of novelty relative to the table and the campaign. It cannot settle priority over unpublished work.

The construction gives a subfamily of **2⁶⁹ distinct labelled graphs**. Four examples are distinguished by their counts of cliques of size eight.

| File | Index | Four-cliques | Eight-cliques | Clique number | Full automorphism group |
|---|---:|---:|---:|---:|---|
| A | 0 | 5,654,336 | 632 | 8 | C₂⁴ |
| B | 0x576200 | 5,654,336 | 672 | 8 | C₂⁴ |
| C | 2⁶⁹ − 1 | 5,656,768 | 584 | 8 | C₂⁴ |
| D | 42 | 5,653,824 | 544 | 8 | C₂⁴ |

Each full group consists of the simultaneous translations of the low four bits of the vertex number. Each has 36 orbits of length 16. In particular none of these examples is Cayley. The number of isomorphism classes and the range of automorphism orders in the family are unknown.

## What made the construction work

The obstruction to keeping one affine plane on the nine sites is easy to see. The three sign polynomials on any fixed line would have to sum to the indicator of a single four-bit word. A quadratic cannot do this. Instead the 15 nonzero words choose **nine different planes**. Each plane is translation-invariant on the sites. The table gives its lines through 0 using the numbering x + 3y on the ternary plane. Translate these four triples to obtain the twelve lines.

| Binary word as an integer | Lines through 0 |
|---|---|
| 1, 2, 3 | 012, 038, 047, 056 |
| 4, 8, 12 | 012, 036, 048, 057 |
| 5, 10, 15 | 012, 037, 046, 058 |
| 6 | 013, 025, 048, 067 |
| 7 | 016, 028, 034, 057 |
| 9 | 018, 027, 036, 045 |
| 11 | 014, 023, 057, 068 |
| 13 | 015, 024, 036, 078 |
| 14 | 017, 026, 035, 048 |

The second step is to **change the labels while keeping every triangle**. At sites 6, 7 and 8, add the quadratic with mask 192 to the second output bit of every incident label. It is the same change for all eight neighbors, so every equality of two labels at a site survives. This changes which sign polynomials are admissible across the edges. The signs can then meet both the bent-function conditions and all 180 triangle equations. This distinction between the incidence structure and its binary labels is useful in other character constructions.

The search scratch files are in the sibling directory planes200_20261212. None are needed to build or verify the graphs.

## Reproduction

Each file contains a single headerless graph6 record followed by LF. The vertex number is 64i + 16r + x in the notation of the proof. Run the following from this directory with Python 3.10 or newer, with assertions enabled. The first three programs use only the standard library.

~~~sh
python3 construct.py --out regenerated
python3 verify.py
python3 audit.py
python3 construct.py --index 42 --out regenerated
python3 verify.py regenerated/srg576_200_42.g6
~~~

* [construct.py](construct.py) uses the printed sign certificate at index zero. It checks all 576 Walsh transforms and all triangle products for each graph it builds.
* [verify.py](verify.py) independently decodes graph6, checks degrees, all 165,600 unordered pairs and counts 8-cliques using bit sets. [Hashes and results](verification.txt)
* [audit.py](audit.py) uses the coefficient tables from the generator. It checks the polar conditions and incidence data separately, recomputes the two binary ranks, checks all 69 basis vectors and reproduces the four files byte for byte. [Results](audit.txt)
* [crosscheck.py](crosscheck.py) uses NetworkX, NumPy and python-igraph in the srg environment. It checks both adjacency identities over the integers, verifies all translations, and obtains the full automorphism orders using Bliss. [Results](crosscheck.txt)
* [cliques.cpp](cliques.cpp), adapted from the campaign's 640/213 counter, counts cliques of every size independently and gives a maximum clique. [Results](cliques.txt)

~~~sh
python crosscheck.py
g++ -O3 -std=c++17 cliques.cpp -o cliques
for f in srg576_200_[ABCD].g6; do ./cliques "$f"; done
~~~
