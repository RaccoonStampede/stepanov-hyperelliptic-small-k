# Small-$K$ rank laws for Stepanov's auxiliary-polynomial matrix on hyperelliptic curves

## Program Overview

- **Paper 1** ([stepanov-hyperelliptic-exact-rank](https://github.com/RaccoonStampede/stepanov-hyperelliptic-exact-rank), manuscript `FFA-26-910`): the large-column regime $K \ge K_{\min}$.
- **Paper 2** (this repository): the small-$K$ regime $1 \le J \le m$, $K < K_{\min}$.
- The two repositories are cross-linked. Each paper keeps a strict split between results proved by hand and laws checked by exact computation.

**Author:** David Hudson (Independent researcher, Yoakum, Texas) — <Davidhudson.weg@gmail.com>

## What is proved by hand, and what is checked by code

Paper 2 studies the same Stepanov condition matrix $W(f;m,J,K)$ as Paper 1, for hyperelliptic curves $y^2=f(x)$, but in the small-$K$ range $1 \le J \le m$ (and $1 \le J < m$ for the staircase), where the generic rank can fall below the Weierstrass-corrected baseline.

**Proved by hand**

- Theorem A: the exact generic rank at $J=m-1$, $m \ge 3$, for $K \ge \max(2d,(m-2)d)$.
- The $J=1$ staircase for $K \ge m$, for every squarefree $f$ in characteristic not $2$, plus an explicit left-kernel basis when $m=2$, $J=1$, and $\operatorname{char}\mathbb{F} \nmid 2d$.
- The slice $K=1$, the orientation-switch lemma, and the sub-range $2K \le m$ of the small-$K$ rule, for every $J \ge 1$ and every squarefree $f$, when $\operatorname{char}=0$ or $p>m$.
- A bounded-$J$ part of the upper half $m/2 < K < m$: full column rank $2JK$ when $2K-m \le \lceil(m-1)/2\rceil$ and $J$ is at most an explicit threshold, under $\operatorname{char}=0$ or $p>d+2m-4$.
- The Padé-flatness obstruction for $m-J \ge 2$.

**Checked by exact computation, not proved by hand**

- The rule $\operatorname{rank} W = 2JK$ on the rest of $m/2 < K < m$ with $1 \le J \le m$. The hand proof stops at a root-evaluation gap (gap G1).
- The generic staircase law $\operatorname{rank}_{\mathrm{gen}} = \min\bigl(2JK,\operatorname{gen}-E(g,m,L)\bigr)$ for $J \ge 2$, $m \ge 3$, and $K \ge m$.

The manuscript states this split in its abstract and status table. The computations are exact finite-field or rational algebra. They support the computational laws; they are not a substitute for a hand proof.

## Repository layout

```
.
├── README.md
├── LICENSE
├── SHA256SUMS.txt
├── paper/
│   ├── paper2.tex     # Locked manuscript (LaTeX source, amsart)
│   └── paper2.pdf     # Compiled manuscript (16 pages)
├── scripts/
│   ├── verify_g1_upper.py   # Exact checks for the upper half m/2 < K < m
│   └── probe_pik.py         # Earlier exact probe of the P/I/K kernels
└── results/
    ├── G1_UPPER_PROOF.md        # Hand-proof note for the upper half
    └── results_g1_upper.json    # Recorded output of verify_g1_upper.py
```

## Building the paper

```bash
cd paper
pdflatex -interaction=nonstopmode paper2.tex
pdflatex -interaction=nonstopmode paper2.tex
pdflatex -interaction=nonstopmode paper2.tex
```

## Reproducing the computations

Requirements for `scripts/verify_g1_upper.py`: Python 3, `python-flint`, and `sympy`. `scripts/probe_pik.py` uses only the Python standard library.

```bash
python3 -B scripts/verify_g1_upper.py
python3 -B scripts/probe_pik.py
```

`verify_g1_upper.py` writes `results_g1_upper.json` next to the script (so into `scripts/` when run as above). The recorded copy is `results/results_g1_upper.json`.

`probe_pik.py` prints its JSON and also writes it to the absolute path `/workspace/working-set/explore/paper2-g1-pik-probe-2026-12-24/results.json`. On a machine without that directory, the write fails after the results have already been printed. The script is included verbatim.

## Checksums

SHA-256 of the locked manuscript, scripts, and result files:

```
b805ad5b9121ee4f221585de5e657faa04ed60790d04dacbc51f8739c23d6a4d  paper/paper2.pdf
e19dc5929afc2a7b06ddd4b5f7dee691018f635ea3b9edb11cd6a0b592d2d5e5  paper/paper2.tex
fdead40ee6eab602987e919d465f1164b738eb41427e1c5c5bf37f6bf7b279bb  scripts/verify_g1_upper.py
403b446502c2cb5325614924fa0fb6189befe7d046eea1a2d0b3c509946f54c6  scripts/probe_pik.py
618663798c35cf7b2fe927e669aaf62b01def67738ad4c3043f6944e8b054f40  results/G1_UPPER_PROOF.md
c3280939c21f1804774ce514f56a9691f26f7e50f09673689b44b11dd0257062  results/results_g1_upper.json
```

`SHA256SUMS.txt` lists every file in this repository except itself, including this README and `LICENSE`.

Verify from the repository root:

```bash
sha256sum -c SHA256SUMS.txt
```

The locked manuscript PDF has SHA-256 `b805ad5b9121ee4f221585de5e657faa04ed60790d04dacbc51f8739c23d6a4d`.

## License

MIT License. Copyright (c) 2026 David Hudson. See [LICENSE](LICENSE).
