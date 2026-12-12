# Strongly regular graphs from character triangles and squares

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25132841.svg)](https://doi.org/10.5281/zenodo.25132841)

Archived on Zenodo: [doi:10.5281/zenodo.25132841](https://doi.org/10.5281/zenodo.25132841).

Paper, graphs, generators and verification for the following strongly regular graphs. All eighteen parameter sets are
listed as open in [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab.html) (checked 12 December 2026).

| parameters | complement | sites | labeled graphs | translation classes | non-isomorphic found | folder |
|---|---|---|---|---|---:|---|
| (768,182,46,42) | (768,585,444,450) | 12 × F<sub>2</sub><sup>6</sup> | 2<sup>180</sup> | 2<sup>132</sup> + 2<sup>80</sup> | 59 | [`srg768_182`](constructions/srg768_182_20261212) |
| (768,177,36,42) | (768,590,454,450) | 12 × F<sub>2</sub><sup>6</sup> | 2<sup>157</sup>, 2<sup>168</sup> (two tables) | 2<sup>85</sup> + 2<sup>61</sup>, 2<sup>96</sup> + 2<sup>61</sup> | 32 | [`srg768_177`](constructions/srg768_177_20261212) |
| (704,190,54,50) | (704,513,372,378) | 11 × F<sub>2</sub><sup>6</sup> | 2<sup>132</sup> | 2<sup>66</sup> + 2<sup>55</sup> | 22 | [`srg704_190`](constructions/srg704_190_20261212) |
| (672,183,54,48) | (672,488,352,360) | 21 × F<sub>2</sub><sup>5</sup> | 2<sup>232</sup> per table | 2<sup>127</sup> per table | 29 | [`srg672_183`](constructions/srg672_183_20261212) |
| (576,250,106,110) = NL<sub>10</sub>(24) | (576,325,184,182) | 9 × F<sub>2</sub><sup>6</sup> (sites F<sub>3</sub><sup>2</sup>) | 2<sup>204</sup> | 2<sup>150</sup> | 23 | [`srg576_250`](constructions/srg576_250_20261212) |
| (576,225,84,90) = NL<sub>9</sub>(24) | (576,350,214,210) | 9 × F<sub>2</sub><sup>6</sup> (sites F<sub>3</sub><sup>2</sup>) | 12<sup>3</sup> · 2<sup>171</sup> | 2<sup>117</sup> per choice of forms | 23 | [`srg576_225`](constructions/srg576_225_20261212) |
| (576,200,64,72) = NL<sub>8</sub>(24) | (576,375,246,240) | 9 × F<sub>2</sub><sup>6</sup> (sites F<sub>3</sub><sup>2</sup>) | 2<sup>69</sup> | 2<sup>19</sup> | 23 | [`srg576_200`](constructions/srg576_200_20261212) |
| (640,210,66,70) | (640,429,288,286) | 10 × F<sub>2</sub><sup>6</sup> (sites = edges of K<sub>5</sub>) | 2<sup>209</sup> | 2<sup>149</sup> (= isomorphism classes) | 20 | [`srg640_210`](constructions/srg640_210_20261212) |
| (640,213,72,70) | (640,426,282,286) | 10 × F<sub>2</sub><sup>6</sup> (sites = edges of K<sub>5</sub>) | 9 · 2<sup>207</sup> | 9 · 2<sup>147</sup> (= isomorphism classes) | 20 | [`srg640_213`](constructions/srg640_213_20261212) |

**Mechanism.** Each site carries a Cayley graph. Between sites, a block is given by a few affine equations
u·x + v·y = q, or by a signed sum of characters. In the basis of binary characters the adjacency matrix splits into
isolated characters, 3×3 "character triangles" with entries ±8, and 4×4 signed squares (in the 576 and 640 graphs).
A triangle with constant diagonal and the right sign product, or a signed square, has only the two eigenvalues r and s
(Theorem 3.3 of the paper).

**Partial geometries.** No member of the (704,190,54,50), NL<sub>9</sub>(24) or (640,210,66,70) family is the point
graph of the partial geometry pg(19,9,5), pg(15,14,6) or pg(15,13,5) allowed by its parameters (no clique meets the
Delsarte–Hoffman bound).

**Exact counts.** For the two 640 families (ten sites indexed by the edges of K<sub>5</sub>, Petersen quotient) a
binary code recovers the sites from the graph, so the translation classes are exactly the isomorphism classes, and
every member is asymmetric (Theorem 11.1).

The constructions were found by GPT 6.3 Astra (OpenAI). The audits, independent checks, the screen of the table
(Section 13) and the paper were produced with Claude Opus 5.5 (Anthropic); see the paper's statement on AI use.

## Layout

| path | content |
|---|---|
| `paper/` | `chartri.tex`, `refs.bib`, `figures/` (TikZ sources; `make_fig_sites.py` generates `fig_sites_a.tikz` and `fig_sites_b.tikz`), compiled `chartri.pdf` |
| `constructions/<row>/` | the original note for each construction (`construction.tex/.pdf`, `README.md`), generator `construct.py`, standard-library verifier `verify.py`, witness graphs (`*.g6`), recorded outputs; `AUDIT.md` and `audit/` hold the independent rebuild from the printed tables, the character-basis decomposition and the random-family isomorphism samples |
| `checks/` | independent recomputation of the solution-space dimensions of Table 2 (`ranks.py`) and of the site-translation ranks (`translations.py`), the GAP Burnside count for Theorem 13.8 (`burnside15.g`), the 704 clique case analysis (`clique704.py`), clique numbers (`cliques.py`, `cliques576.py`, `cliques640.py`), A₄ labeling of the 768/182 sites (`a4.py`), and `verify_all.log` |
| `sweep/` | the screen of Section 13: stages A–P, the screen with signed squares (`squares/`) and with K_t components (`kt/`), the rigid-block cases (`t960b.py`, `t288/`), the classification of degree-24 blocks (`flat24/`); `NOTE.md` describes each stage |
| `data/` | snapshot of the open rows of Brouwer's table used by the screen (9 December 2026) |

## Reproduce

```sh
./verify_all.sh            # PYTHON=/path/to/python if needed; part 2 needs numpy, scipy, networkx, python-igraph
cd paper && pdflatex chartri && bibtex chartri && pdflatex chartri && pdflatex chartri
```

Each construction folder's `README.md` explains how to regenerate the graphs and family members from seeds.
`CHECKS.md` lists every claim of the paper with the program and log that support it.

## License

CC BY 4.0 (see `LICENSE`).
