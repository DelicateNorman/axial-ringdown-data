# One axial tone of Schwarzschild ringdown

[Ten-page note](proof.pdf) · [Text and references](proof.md) · [Research record](log.md) · [38 selected redacted tool events](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), joint proposers, equal shares. 18 December 2026. For review.

At fixed mass the question asks whether one axial fundamental **formal expansion**, truncated to one real coefficient per independent response, suffices at every curvature cutoff from five on. The input is the order-reduced metric problem of Peng and Feng, cited in the note. Sections 4 and 7 give two partial results: injectivity with several overtones at any finite cutoff, and the minimum-length fundamental test through cutoff 256. No claim about the precision of experimental extraction, convergence, or exact finite-multipole data.

## Reproduction

Use Python 3.12.3 with python-flint 0.9.0, NumPy 2.5.5 and SymPy 1.14.0. Keep assertions enabled. Run from this directory.

```sh
python3 -B verify.py
python3 -B controls.py
python3 -B symbolic.py
python3 -B laurent.py
```

- [Certificate](minors.csv) · [verifier](verify.py) · [full output](checked.out). Recomputes the complete matrix by two routes and checks exact CSV bytes. For a fast partial check use `python3 -B verify.py --top 16`. The allowed replay cutoffs are 7 to 256, each including the degrees from five up. Use `--method jets` or `--method moments` to check by a single route. The prime and basis are fixed, not read from the certificate.
- [Logarithmic derivative](jets.py) computes the transpose of the regular Riccati recurrence once and handles the shift of the tortoise coordinate by a primitive. [Moment method](moments.py) uses hypervirial identities, energy differentiation and the unshifted coordinate with a kinetic insertion. These two routes share the ordered basis, FLINT arithmetic and the published physical model. The second uses [radial integration and oscillator recursion](oscillator.py) for its radial inputs.
- [Controls](controls.py) · [results](controls.out). Direct Gaussian oscillator recursion with exact rational coefficients checks the entries through degree 16 after reduction and the ranks over the rationals. The controls also check the gravitational row of Dolan–Ottewill Table 1, the effect of dropping the kinetic term and rejection of damaged certificate prefixes.
- [Symbolic calculation](symbolic.py) · [output](symbolic.out). Checks the two nontrivial asymptotic constraints in the mixed-degree theorem, the peak value from Feng–Peng and the phase-neutral examples. [Laurent check](laurent.py) · [output](laurent.out) uses independent metric integration and polynomial division at eleven degrees.

A nonzero residue proves the corresponding rational determinant is nonzero. A zero residue or a failed check by itself is inconclusive. A counterexample would need an exact rational singularity or equivalent proof at a specified degree. None of the checks certifies infinitely many determinants. For another cutoff the module functions can be used separately, with suitable prime and precision bounds; the included certificate ends at 256.

To build the note with Pandoc, pdfLaTeX, newtx, Source Sans Pro and needspace:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for literature, derivations, calculations, checks and writing, plus the software above, Ruff, Poppler, arXiv, DataCite and GitHub CLI. Equal contributions (50% each): supervision and computational resources. Text and data under CC BY 4.0, code under Apache-2.0. External sources retain their own licenses.
