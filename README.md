# Strongly regular graphs from character triangles and squares

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25132841.svg)](https://doi.org/10.5281/zenodo.25132841)

Archived on Zenodo: [doi:10.5281/zenodo.25132841](https://doi.org/10.5281/zenodo.25132841).

Paper, graphs, generators and verification for the following strongly regular graphs. All sixteen parameter sets are
listed as open in [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab.html) (checked 12 December 2026).

| parameters | complement | sites | parameter bits | translation classes | non-isomorphic found | folder |
|---|---|---|---|---:|---|
| (768,182,46,42) | (768,585,444,450) | 12 × F₂⁶ | 180 | 2^132 + 2^80 | 59 | `constructions/srg768_182_20261212` |
| (768,177,36,42) | (768,590,454,450) | 12 × F₂⁶ | 157, 168 | 2^85 + 2^61, 2^96 + 2^61 | 32 | `constructions/srg768_177_20261212` |
| (704,190,54,50) | (704,513,372,378) | 11 × F₂⁶ | 132 | 2^66 + 2^55 | 22 | `constructions/srg704_190_20261212` |
| (672,183,54,48) | (672,488,352,360) | 21 × F₂⁵ | 232 per table | 2^127 | 29 | `constructions/srg672_183_20261212` |
| (576,250,106,110) = NL₁₀(24) | (576,325,184,182) | F₃² × F₂⁶ | 204 | 2^150 | 23 | `constructions/srg576_250_20261212` |
| (576,225,84,90) = NL₉(24) | (576,350,214,210) | F₃² × F₂⁶ | 171 per choice of 12³ forms | 2^117 per choice | 23 | `constructions/srg576_225_20261212` |
| (640,210,66,70) | (640,429,288,286) | E(K₅) × F₂⁶ | 209 | 2^149 = isomorphism classes | 20 | `constructions/srg640_210_20261212` |
| (640,213,72,70) | (640,426,282,286) | E(K₅) × F₂⁶ | 207, × 9 | 9 · 2^147 = isomorphism classes | 20 | `constructions/srg640_213_20261212` |

**Mechanism.** Each site carries a Cayley graph. Between sites, a block is given by a few affine equations
u·x + v·y = q. In the basis of binary characters the adjacency matrix splits into isolated characters and 3×3
"character triangles" with entries ±8, and (for the two 576 graphs) 4×4 signed squares. A triangle with constant
diagonal and the right sign product, or a signed square, has only the two eigenvalues r and s (Theorem 3.3 of the
paper). No member of the (704,190,54,50) family has a 20-clique, so
none is the point graph of a partial geometry pg(19,9,5); likewise no member of the NL₉(24) family has a 16-clique,
so none is the point graph of a pg(15,14,6), and no member of the (640,210,66,70) family has a 16-clique, so none is the
point graph of a pg(15,13,5). For the two 640 families (ten sites indexed by the edges of K₅, Petersen quotient) a
binary code recovers the sites, and the translation classes are exactly the isomorphism classes; all members are
asymmetric.

The constructions were found by GPT 6.3 Astra (OpenAI). The audits, independent checks, the screen of the table
(Section 13) and the paper were produced with Claude Opus 5.5 (Anthropic); see the paper's statement on AI use.

## Layout

| path | content |
|---|---|
| `paper/` | `chartri.tex`, `refs.bib`, `figures/` (TikZ sources; `make_fig_sites.py` generates `fig_sites.tikz`), compiled `chartri.pdf` |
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
