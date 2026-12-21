# AI index

Version 0.1.0-candidate, doi:[10.5281/zenodo.25504284](https://doi.org/10.5281/zenodo.25504284). Start with [paper.pdf](paper.pdf) and [README.md](README.md). Release records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (what was replayed), [RESEARCH_GATES.json](RESEARCH_GATES.json) (dated prior-art searches and open limitations), [CITATION.cff](CITATION.cff). [SHA256SUMS](SHA256SUMS) lists the paper, code and documentation files; [MANIFEST.sha256](MANIFEST.sha256) lists every file of the release except itself.

This record states how the paper and programs in this bundle were produced and checked, so that readers can judge what kind of evidence they offer.

## What was AI-assisted

- **Research and proof.** The proof strategy, the written analytic arguments (Sections 3–7 of [paper.tex](paper.tex)) and all programs were developed with AI assistance, through several rounds of drafting and repair.
- **Exposition.** The introduction, claims table, notation table, figure, discussion and plain-language summary were written with AI assistance in the final revision.
- **Literature and coverage.** Searches for prior work and the audit of Nazareth's Procedure P in [coverage.py](coverage.py) were carried out with AI assistance. Bibliographic details were checked against publisher metadata.

## How it was checked

- **Exact replay.** [verify.sh](verify.sh) reruns every finite step of the proof in exact arithmetic: the census of 356 classes, zero propagation, the 15 splits, the 72 placements, the contraction bounds, the construction of the nine equations and the rank certificates over Q[t]. See [README.md](README.md).
- **Two equation builders.** [algebra.py](algebra.py) and [derive.py](derive.py) build the equations by different routes and must agree coefficient by coefficient in all 2,752 branches.
- **Negative controls.** [negative_controls.py](negative_controls.py) injects twelve faults, each of which must be rejected for the intended reason.
- **Separate recomputation.** [coverage.py](coverage.py) recomputes the partition into 356 classes and their sizes with code separate from schedule.py. It does not recompute zero propagation or the placements. During internal review a separate implementation of zero propagation (not included here) reproduced the 287 + 7 + 62 partition and the 72 placements.
- **Adversarial model review.** Two rounds of adversarial review by a second AI model, an initial review and a final referee check, examined the proof and code. Every objection was resolved in the text or code. A further five-perspective simulated referee review found no critical issue; its points on exposition, literature and verifier detail were adopted.
- **Floating-point sanity runs.** These played no part in the proof. Every class representative converged, including starts placed close to the configuration the proof excludes.

## Limits

- The work has not been peer reviewed.
- Nothing is formalised in a proof assistant.
- The finite computation does not verify the analytic reduction from the iteration to the boundary equations. That reduction is a written proof.
- The result concerns exact arithmetic, real symmetric matrices of order five, the angle rule |φ| ≤ π/4, the identity at zero pivots and either sign at ties. It says nothing about rates for the 62 hard classes, rounding errors or larger orders.
- No priority claim is made.
