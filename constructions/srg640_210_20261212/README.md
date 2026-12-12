# Strongly regular graphs with parameters (640, 210, 66, 70)

[Construction and proof](construction.pdf) · [TeX](construction.tex) · [Graph A](srg640_210_A.g6) · [Brouwer’s table](https://aeb.win.tue.nl/graphs/srg/srgtab601-650.html)

The table and local snapshot marked this row open on 12 December 2026. The complement has parameters (640, 429, 288, 286).

The construction has exactly **2¹⁴⁹ isomorphism classes** on one fixed Walsh support. Every member is asymmetric. None has a 16-clique, so none is the point graph of a pg(15,13,5). The existence of such a geometry is a separate problem. The isomorphism count applies to the family in the note. Other supports and other constructions could give more graphs on this row.

## Four examples

Each file is one headerless graph6 record with a trailing LF. Vertex 64i+x represents x in site i. The numbering of sites is on the first page of the proof.

| Graph | Labeled seed | Four-cliques | Ten-cliques | Clique number | Automorphism order |
|---|---|---:|---:|---:|---:|
| [A](srg640_210_A.g6) | 0 | 7,142,528 | 32 | 10 | 1 |
| [B](srg640_210_B.g6) | 1 | 7,142,144 | 32 | 10 | 1 |
| [C](srg640_210_C.g6) | 2²⁰⁹ − 1 | 7,143,040 | 32 | 10 | 1 |
| [D](srg640_210_D.g6) | 0x6402106670 | 7,140,736 | 4 | 10 | 1 |

Each graph alone certifies existence. The different four-clique totals distinguish these four examples independently of the general counting proof.

## Reproduce with Python 3.10 or later

Run the following from this directory. The commands in this section use the standard library.

```sh
python3 verify.py
python3 construct.py --out rebuilt
for file in srg640_210_*.g6; do cmp "$file" "rebuilt/$file"; done
python3 table_audit.py
python3 rigidity.py
python3 classify.py
python3 classify.py 123
python3 verify.py class_7b.g6
```

* [verify.py](verify.py) decodes graph6 independently, tests all 640 degrees and 204,480 unordered pairs per file and counts four-cliques. [Results and SHA-256 hashes](verification.txt).
* [construct.py](construct.py) makes the four examples or takes a labeled seed in the interval [0, 2²⁰⁹). Use `--seed 123` for a single example. It reads 11 bits for each of four triples, 15 bits for each of six triples, then five bits for each Petersen edge, low bits first.
* [table_audit.py](table_audit.py) parses the printed tables from the TeX source, checks them against the generator and directly evaluates the physical adjacency formulas against every entry of A. [Results](formula.txt).
* [rigidity.py](rigidity.py) runs the finite checks of Sections 6–8 from A, including the binary code, recovery of the sites, action of all 2,160 local linear maps and rank of the translation equations. [Results](rigidity.txt).
* [classify.py](classify.py) takes a **class index** in [0, 2¹⁴⁹). Distinct indices always give nonisomorphic graphs. The program writes the index in hexadecimal in the filename. With no argument it checks the 60 translation generators and lists the 60 seed positions fixed to zero. The remaining 149 positions hold the index, least significant bit first. [Results](classification.txt).

## Additional checks

These use NumPy, NetworkX, python-igraph and a C++17 compiler.

```sh
python3 crosscheck.py
python3 audit_support.py srg640_210_*.g6
g++ -O3 -std=c++17 cliques.cpp -o cliques
for file in srg640_210_*.g6; do ./cliques "$file"; done
```

* [crosscheck.py](crosscheck.py) checks the matrix identities for the graphs and complements using 32-bit integer arithmetic and obtains automorphism orders via Bliss. [Results](crosscheck.txt).
* [audit_support.py](audit_support.py) recovers the support from each export without importing the generator. It tests all sign vectors on individual blocks for binary entries and the square condition. It then joins the choices by triangle parity. This independent count gives 2²⁰⁹ labeled signings. [Results](support.txt).
* [cliques.cpp](cliques.cpp) counts all cliques in increasing order of their vertices. [Counts and maximum cliques](cliques.txt).

## How the construction was found

The 576-vertex constructions used 64-point sites and a gap of 24 between restricted eigenvalues. Here the same gap allows couplings of magnitude eight. A Petersen quotient divides the work between intersecting and disjoint pairs of edges of K₅. The intersecting pairs split into ten site triples.

The new freedom is that some of the triangles can use the negative local eigenvalue. In three triples, two of the seven points of a Fano plane have to carry the opposite triangle product. Their indicator is quadratic, so its polar form prescribes the sum of the three radicals. The radicals also dictate the shifts between the two signed squares in each block. That gives a local matching condition at each end of a block.

The discovery search matched these conditions with the Petersen edges and the four-bit quadratic labels. The rigidity proof uses a different property. The cubic part of the binary adjacency function survives every sign change. Eight-point dependencies in the binary adjacency code then recover the original sites for every graph in the family. The search is unnecessary to generate, verify or distinguish the resulting graphs.
