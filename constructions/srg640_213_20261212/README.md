# Strongly regular graphs with parameters (640, 213, 72, 70)

[Construction and proof](construction.pdf) · [TeX](construction.tex) · [Graph A](srg640_213_A.g6) · [Brouwer’s table](https://aeb.win.tue.nl/graphs/srg/srgtab601-650.html)

The table and the campaign snapshot both marked this row open on 12 December 2026. The complement has parameters (640, 426, 282, 286).

There are **9 × 2¹⁴⁷ isomorphism classes** on the fixed Walsh support in the note. Every member is asymmetric and has at least 64 cliques of size 12. The count applies to this family. Other supports could give further classes on the same row.

## Four examples

Each file is a single headerless graph6 record with a trailing LF. Vertex 64i+x represents x at site i. The numbering of sites is on page 1 of the proof.

| Graph | Labeled seed | Four-cliques | Twelve-cliques | Clique number | Automorphism order |
|---|---|---:|---:|---:|---:|
| [A](srg640_213_A.g6) | 0 | 9,935,296 | 64 | 12 | 1 |
| [B](srg640_213_B.g6) | 1 | 9,934,656 | 64 | 12 | 1 |
| [C](srg640_213_C.g6) | 9 × 2²⁰⁷ − 1 | 9,935,808 | 64 | 12 | 1 |
| [D](srg640_213_D.g6) | 0x6402137270 | 9,935,040 | 64 | 12 | 1 |

Each file independently certifies existence. The four-clique counts distinguish the examples independently of the general isomorphism proof. The exact clique number and exact number of twelve-cliques above have been checked for these four examples.

## Reproduce

The first group of commands uses Python 3.10 or later and the standard library. Run from this directory.

```sh
python3 verify.py
python3 construct.py --out rebuilt
for file in srg640_213_*.g6; do cmp "$file" "rebuilt/$file"; done
python3 table_audit.py
python3 rigidity.py
python3 cliques_lower.py
python3 classify.py
python3 classify.py 123
python3 verify.py class_7b.g6
```

* [verify.py](verify.py) directly decodes graph6, checks every degree and all 204,480 unordered pairs per file, and counts four-cliques. It imports no generator code. [Verification and file hashes](verification.txt).
* [construct.py](construct.py) produces the four examples by default. Use `--seed 123` to generate one labeled graph. Each seed in [0, 9 × 2²⁰⁷) works.
* [table_audit.py](table_audit.py) parses the data tables from the TeX file and directly evaluates the physical adjacency formulas against every entry of A. [Results](formula.txt).
* [rigidity.py](rigidity.py) checks the finite steps of Sections 7 and 8 using graph A and the graph6 decoder. It verifies the code ranks, recovery of the site partition, the action of the 1,008 local linear maps and the translation rank. [Results](rigidity.txt).
* [cliques_lower.py](cliques_lower.py) verifies the two translation orbits of blocks and the clique extension counts in Section 6. [Results](lower.txt).
* [classify.py](classify.py) takes a **class index** in [0, 9 × 2¹⁴⁷) and writes the representative with its index in hexadecimal in the filename. Distinct indices give nonisomorphic graphs. With no argument it checks the action of the 60 translation generators on all 330 triangle edges. [Results](classification.txt).

## Additional checks

These use NumPy, NetworkX, python-igraph and a C++17 compiler.

```sh
python3 crosscheck.py
python3 audit_support.py srg640_213_*.g6
python3 test_generator.py
g++ -O3 -std=c++17 cliques.cpp -o cliques
for file in srg640_213_*.g6; do ./cliques "$file"; done
```

* [crosscheck.py](crosscheck.py) reads the graphs with NetworkX, verifies the two adjacency identities with integer arithmetic, and computes automorphism orders with Bliss. [Results](crosscheck.txt).
* [audit_support.py](audit_support.py) recovers the support directly from each export and tests all signs on individual blocks. It enforces binary entries, the signed-square products and then the triangle products across each triple. [Independent count of 9 × 2²⁰⁷ labeled signings](support.txt).
* [test_generator.py](test_generator.py) enumerates every local choice made by the generator, testing it against the recovered block signings and triangle parity. [Results](generator.txt).
* [cliques.cpp](cliques.cpp) enumerates all cliques in increasing vertex order. [Counts and maximum cliques](cliques.txt).

## Index convention

A labeled seed has 203 low bits and a quotient in [0, 144). From the least significant bit, the four-bit triples use 11, 11, 10, 11, 10 bits. The five three-bit triples then use 15 bits each and the 15 Petersen edges use five bits each. The two base-12 digits of the quotient select the two type II mask triples, in table order. The normalized triples are sorted lexicographically with the second bit of each of the first two masks cleared. The two cleared bits are free parameters in the ten-bit fields.

For the class index, drop the 60 pivot bit positions in classification.txt. This leaves 143 low bits and the same quotient in [0, 144). Each orbit of independent translations contains exactly one seed with all those pivot bits zero.

## What changed from degree 210

The two constructions use the same Petersen graph on ten sites. Changing the internal graph to a Latin square graph raises the quotient diagonal from 18 to 21. This leaves just 21 labels per site with the larger nonconstant eigenvalue. The solution uses five triples on four bits and five on three bits. Sites 8 and 9 use three four-bit maps each, while site 0 uses only three-bit maps.

The sign product has to switch between the two local eigenvalues. In both kinds of triple a codimension-two subspace picks out the larger eigenvalue. Its complement is detected by the Boolean OR of two bits, a quadratic polynomial. Distributing this polynomial over the three edges supplies the required signs. The type II choice also gives the extra factor of nine in the count.

For the isomorphism proof the useful binary code is the row span of A+I. The three coordinate subspaces defining the Latin square graph meet at zero, so adding the diagonal makes its binary adjacency a sum of three cubic indicators. The cubic terms of all cross blocks are independent of the signs. This makes the site reconstruction work uniformly.
