# Strongly regular graphs with parameters (704, 190, 54, 50)

[Construction and proof](construction.pdf) · [TeX source](construction.tex) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab701-750.html)

The table and the campaign snapshot mark the parameter pair open. The two witnesses have 66,880 edges and spectrum 190 (once), 14 (285 times), −10 (418 times). The complements have parameters (704, 513, 372, 378).

| Graph | Seed | Automorphism group | Clique number | Four-cliques |
|---|---:|---|---:|---:|
| [A](srg704_190_A.g6) | 0 | cyclic of order 11 | 8 | 4,744,608 |
| [B](srg704_190_B.g6) | 1 | trivial | 9 | 4,742,560 |

The four-clique counts certify nonisomorphism. Page 3 proves that no member of this family contains a 20-clique. Thus no member is the point graph of a partial geometry pg(19,9,5). Existence of such a geometry is a separate question.

## Verification

Run in this directory with Python 3.10 or later. All but the optional cross-check use only the standard library.

```sh
python3 verify.py
python3 check_note.py
python3 construct.py --out regenerated
python3 verify.py regenerated/*.g6
python3 construct.py --seed 0x123456789abcd --out regenerated
python3 verify.py regenerated/*abcd.g6
```

- [verify.py](verify.py) reads graph6 directly. It checks each degree, all 247,456 unordered pairs per graph and the four-clique counts. The [recorded output](verification.txt) includes SHA-256 hashes.
- [check_note.py](check_note.py) reads the two tables from the TeX source, checks the adjacency rule against graph A on every pair and validates the triangle certificate without importing the generator.
- [construct.py](construct.py) checks the internal character sums and the matching and sign constraints. The lower 122 bits of a seed specify the free columns of the binary parity system. The upper ten bits specify the site choices. The seed range is 0 through 2^132 − 1. The proof counts labeled graphs. The number of isomorphism classes is unknown.
- [crosscheck.py](crosscheck.py) is optional. NetworkX decodes each file, NumPy checks the full matrix identity in integer arithmetic, and igraph computes the automorphism group order with Bliss and the clique number. See [crosscheck.txt](crosscheck.txt).

Vertex labels are 64i + x with i in 0 through 10 and x in 0 through 63. Translation i → i+1 modulo 11 generates the automorphism group of A.

## What transferred from the 768 constructions

The degree-182 graph on 768 vertices has the same restricted eigenvalues. For eleven sites with every cross-site degree equal to 16, a within-site degree of 30 gives quotient 14I + 16J. Its two eigenvalues already match the target. The main design problem is then to organize the nonconstant characters at each site into triangles.

A parity count suggested the local graph. Each degree-16 block has twelve coefficients of magnitude 8 on the nonconstant characters. At the origin its adjacency entry is (2 + sum of the twelve signs)/8. This forces either three or seven negative signs. There are 55 site pairs, so the number of negative-product triangles must be odd. A triangle has negative product exactly for diagonal 6. With 15 such labels per site there are 55 of these triangles.

The fifteen labels come from the graph of a pair of quadratic Boolean functions on four bits with zero omitted. Each function and their sum is bent. This gives the three sets of ten internal differences in the proof. In the adjacency table, labels occur in triples summing to zero. At a single site the twenty rows can therefore be viewed as vertices of a cubic graph with thirty edges. Each label bit is a binary cycle. The four low bits form a four-dimensional space of cycles whose fifteen nonzero words all have weight 16. Each has weight eight on both halves of the label set, split according to whether the pair contains a diagonal-6 character. This criterion made it practical to identify the labeling. The remaining matching and sign equations were solved over the binary field, as in the degree-177 construction.

The discovery scripts in the campaign workspace are in the sibling folder `cycle704_20261212`. The first witness came from the first placement reported for model 0. All files required to reconstruct and check the graphs are in this folder.
