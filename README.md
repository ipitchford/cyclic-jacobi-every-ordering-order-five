# Every cyclic Jacobi ordering converges for real symmetric matrices of order five

> **Note, 23 December 2026.** This candidate is superseded by the published paper *Cyclic Jacobi orderings: convergence through order five and failure from order six* ([release page](https://evidencepress.org/releases/cyclic-jacobi-convergence-threshold/), doi:[10.5281/zenodo.25581020](https://doi.org/10.5281/zenodo.25581020)). It proves convergence for every cyclic ordering at every order up to five, credits Hansen (1963), and settles the next case: at order six there is a cyclic ordering and a starting matrix for which the iteration does not converge to diagonal form, so six is the smallest order at which convergence can fail. The statement below that orders six and above remain open is therefore out of date. The DOI reserved for this candidate (10.5281/zenodo.25504284) was never registered and does not resolve. The files attached to release v0.1.0-candidate are unchanged.

> **Note, 21 December 2026.** The example in Remark 2 of the paper is not new in kind, and the paper should have said so. E. R. Hansen, *On cyclic Jacobi methods*, J. Soc. Indust. Appl. Math. 11 (1963), 448–459, Theorem 3, already gave a cyclic ordering and a 4×4 symmetric matrix for which rotations by ±π/4 at zero pivots with equal diagonal entries prevent convergence. Hansen also noted that it was not known whether requiring the identity at zero pivots assures convergence for every ordering. A fuller paper with this credit is in preparation and will replace this candidate. Theorem 1 is unaffected. The files attached to release v0.1.0-candidate are unchanged.

Version 0.1.0-candidate · doi:[10.5281/zenodo.25504284](https://doi.org/10.5281/zenodo.25504284) · release records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [RESEARCH_GATES.json](RESEARCH_GATES.json), [CITATION.cff](CITATION.cff), [MANIFEST.sha256](MANIFEST.sha256)

[The paper](paper.pdf) proves that the cyclic Jacobi method converges in exact arithmetic for every one of the 10! = 3,628,800 cyclic orderings of the ten pairs of a real symmetric 5×5 matrix. The rule is the standard one: each rotation annihilates its pivot with angle |φ| ≤ π/4, a zero pivot gives the identity, and either sign may be chosen at each nonzero pivot with equal diagonal entries. The case of order four was proved by Begović Kovač and Hari (Numer. Algorithms 78, 2018); orders six and above remain open. The zero-pivot rule cannot be dropped: Remark 2 gives an exact two-sweep cycle of order four when nonidentity rotations are allowed at a zero pivot with equal diagonals.

The proof is computer-assisted. The analytic arguments are written proofs (Sections 3–7 of the paper); the finite steps are exact computations replayed by the scripts here. Nothing is formalised in a proof assistant, and the work has not been peer reviewed. See [AI_INDEX.md](AI_INDEX.md) for how the work was produced and checked.

## Replay

Use a POSIX shell and a Python 3.14 environment with python-flint 0.9.0. Run from the unpacked directory.

~~~sh
./verify.sh quick
./verify.sh full
~~~

Both modes first verify the 18 entries of SHA256SUMS and run the complete exact proof computation under Python optimization. Full mode then tests rejection of twelve deliberate faults and runs the coverage audit. Expect exit status zero and the final line `PASS quick` or `PASS full`. Any failed check is fatal. No network, LaTeX, temporary files or writable installation directory are needed. The scripts use one FLINT thread. Measured on an Apple-silicon desktop: about 31 s for quick and 37 s for full.

The reference environment is CPython 3.14.7 (`.python-version`), python-flint 0.9.0 (`requirements.txt`) and FLINT 3.6.0. The verifier enforces the python-flint version and a single thread and reports the interpreter and FLINT versions. Distribution wheels are not hash-locked or bundled. To prepare an isolated environment, run the following in a writable location with paths adjusted.

~~~sh
python3.14 -m venv jacobi-env
jacobi-env/bin/python -m pip install -r /path/to/bundle/requirements.txt
PYTHON="$PWD/jacobi-env/bin/python" /path/to/bundle/verify.sh full
~~~

The launcher defaults to `python3.14`; set `PYTHON` to an absolute executable path to override it. It disables bytecode writes and ignores Python environment variables. Invoking the individual Python programs bypasses the manifest check. The manifest detects changes relative to the supplied list; verify the archive digest separately if authenticity of that list matters.

## Files

| File | Purpose |
|---|---|
| paper.tex, paper.pdf | Proof, algorithm descriptions, references and scope |
| cycle.py | All twelve congruences of Remark 2 in the quadratic field. Run it directly to print the matching table. |
| schedule.py, cases.json | Reconstruct the 356 oriented classes, generalized serial membership, zero propagation, the 15 splits where needed, and all surviving cuts (Finite computations 4 and 5). |
| bounds.py, bounds.txt | Check contraction windows for 287 classes: 272 one-sweep and 15 two-sweep certificates (Section 4.2). |
| algebra.py | Construct the nine quadratics, test the unit case, and prove full rank for every positive nonunit parameter by polynomial elimination (Finite computation 10). |
| derive.py | Independently parse the raw cuts, apply formal matrix congruences and compare the unit rows, all quadratic coefficients and the entire cubic lift with the arrays used in the rank tests. |
| verify.py, verify.sh | Run the checks and enforce the expected counts. |
| negative_controls.py | Modify inputs and coefficient arrays in memory and require the intended rejection reason. |
| coverage.py | Auxiliary, not part of the proof: recompute the 356 classes and their sizes with code separate from schedule.py, find the classes reached by Nazareth's Procedure P (1975), and classify all 720 parallel orderings of order five (Section 10). Standard library only. |
| AI_INDEX.md, LICENSE.md | How the work was produced and checked; licences. |

Each JSON row gives the anchored representative, number of labelled words, generalized serial flag, representative of the reverse, and a dictionary taking each surviving singleton index to its cut. The digits 0–9 encode the pairs 01, 02, 03, 04, 12, 13, 14, 23, 24, 34. In bounds.txt each row gives the representative, cut, number of sweeps and propagation depth. Expected count lines (oriented classes, reversal-paired classes, labelled words):

~~~text
serial 165 93 1034880
free 122 69 839040
split 7 4 30480
four 62 34 1724400
one sweep 272 two sweeps 15
placements 72 quadratic 0 cubic 2752 unit 2752 moduli 15858
independent coefficient comparisons 2752 branches
~~~

“Quadratic 0” means that in every branch the generic test on the quadratic matrix fails and the cubic lift is used. The unit case uses the exact involution. The two equation constructions share the spectral reduction and FLINT; their agreement checks the translation of the boundary identities into polynomials, not the analytic reduction itself.

The negative controls cover a missing class, inflated class size, omitted singleton, wrong weak class, smaller depth, rank loss at a positive irrational parameter, free monomial, changed cycle sign, changed unit, quadratic and cubic coefficients, and an insufficient unit-case cut.

## Coverage by earlier work

`coverage.py` generates every ordering produced by Nazareth's Procedure P (Linear Algebra Appl. 12 (1975) 151–164, §2.1), both with consecutive splits as written and with arbitrary subset splits (Remark 2 of that paper). Both readings reach the same 174 of the 356 oriented classes: all 165 generalized serial classes and nine others, but none of the 62 classes with four tied limits. The remaining 182 classes contain 2,521,920 of the 3,628,800 orderings and are reached by neither family. At order four Procedure P reaches four of the five classes and misses the parallel class.

Of the 720 orderings of order five that run the ten pairs as five rounds of two disjoint pairs, 120 lie in the row-cyclic class and 600 in the four-tied class `0124637589`: the class depends on the order of the rounds. The Brent–Luk ordering shown in Luk and Park (1989, Fig. 11) lies in the row-cyclic class. The circle-method schedule built in the script (word 14,23,04,12,03,24,02,13,01,34 in labels 0–4) lies in the four-tied class. The 182 classes have not been compared with every other family in the literature. No priority claim is made.

## Rebuild the paper

The PDF was built with pdfLaTeX and latexmk from TeX Live 2026 (newtx, amsmath, amsthm, mathtools, geometry, fancyhdr, microtype, booktabs, tabularx, xcolor, tikz, hyperref). In a writable copy use a separate output directory to preserve the verified PDF.

~~~sh
mkdir -p build
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
~~~

## Licence

Text: CC0 1.0. Code: MIT. See [LICENSE.md](LICENSE.md).
