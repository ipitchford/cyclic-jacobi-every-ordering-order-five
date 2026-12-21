# Release replay

The frozen candidate package (18 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files, before the release was assembled. The released files differ from the replayed bytes only as follows: the DOI
and version were added to the date line of `paper.tex` and `paper.pdf` was rebuilt from that source with
`latexmk -norc -pdf -halt-on-error` (17 pages; every label keeps its number and page); a line with the DOI and links to the
release records was added to `README.md` and `AI_INDEX.md`; `SHA256SUMS` was regenerated. Added: this receipt,
`RESEARCH_GATES.json`, `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256` and `.github/workflows/verify.yml` (records
CC0-1.0; workflow MIT). No code or data changed: every `.py` and `.sh` file, `cases.json` and `bounds.txt` are
byte-identical to the replayed ones.

- Replayed ZIP: SHA-256 `7f5c788c9ed6a8dbccde4ca273ef498355d2e746b39a2a64a2a72265dfd34e54`.
- Started 2026-12-21T20:31:02Z; ended 2026-12-21T20:31:41Z (UTC).
- Machine: Apple M2 8 cores, 16 GB; CPython 3.14.7, python-flint 0.9.0, FLINT 3.6.0; one thread.

## Results

1. `SHA256SUMS` matched all 18 listed files before the run.
2. `PYTHON=<CPython 3.14.7> sh verify.sh full` exited 0 and ended with `PASS full`. The script runs the programs under
   Python optimization (`-O`). The count lines equal those listed in the README. All twelve deliberate faults were
   rejected.
3. The coverage audit reached 174 of the 356 classes by Procedure P (165 generalized serial and nine others, none of the 62
   four-tied classes), and split the 720 parallel orderings 120/600, as stated in Section 10 of the paper.
4. No Python file contains an `assert` statement (8 files scanned), so no check can be disabled by `python -O`.
5. `paper.tex` was rebuilt on a separate extraction (pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026)); the rebuilt PDF has 17 pages and its text equals the
   text of the shipped candidate PDF.
6. The run changed no shipped file.

Wall times depend on the machine and its load and are not part of any comparison.

## Other runs

- Research CI on GitHub (ubuntu-24.04, CPython 3.14.7) checks both manifests and runs the exact verifier in quick mode; see the
  repository's Actions page.

This is a replay by the producer, not an independent reproduction.
