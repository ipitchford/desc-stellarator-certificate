# AI index: certified distance from a DESC stellarator benchmark to an exact MHD equilibrium

Machine-oriented map of this package. Human readers should start with [README.md](README.md) and the [paper](manuscript.pdf).

## Subject

- Field: ideal magnetohydrodynamics (MHD), stellarator equilibria, computer-assisted proof, code verification.
- Object: the archived DESC (Fourier-Zernike) solution of Landreman's sheared analytic three-dimensional equilibrium, configuration A, two field periods, shipped as a bit-exact text export [data/desc-h5-dump.json](data/desc-h5-dump.json) of the upstream HDF5 file (SHA-256 cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f; upstream MIT licence in [data/LICENSE](data/LICENSE)); reader, regeneration and bit-for-bit check in [code/desc_data.py](code/desc_data.py).
- Physical quantities: static ideal MHD, (curl B) x B = mu0 grad p, div B = 0; mu0 fixed at 1.25663706127e-6.

## Claims and where they are checked

| Claim (number in the final PDF) | Kind | Evidence |
|---|---|---|
| Lemma 1: exact witness solves MHD on a nested tube, field above 0.16 T | analytic + exact algebra | [code/identity.py](code/identity.py), [data/identity.json](data/identity.json) |
| Theorem 3(a): matched positions within 65 micrometres, field within 0.18 mT, transform within 1.21e-4; same-point field 0.09 mT and pressure 0.49 Pa | computer-assisted proof | [code/maketables.py](code/maketables.py), [code/grid.cpp](code/grid.cpp), [code/bounds.py](code/bounds.py), [logs/bounds.txt](logs/bounds.txt), [data/grid.txt](data/grid.txt) |
| Theorem 3(b): stored pressure, flux, current profiles versus exact (checks benchmark inputs, not the solve) | computer-assisted proof | [code/profiles.py](code/profiles.py), [logs/profiles.txt](logs/profiles.txt) |
| Theorem 8, Table 4: perturbation budgets, exact endpoint rescaling, coil estimate | proof given Theorem 3 | [code/perturb.py](code/perturb.py), [logs/perturb.txt](logs/perturb.txt) |
| Proposition 9, Lemma 10: angular equations on prescribed tori, smooth through the axis | analytic proof | manuscript Section 7 |
| Lemma 11: axis identity (AX) | analytic proof; floating-point positive control on the exact witness in three charts (relative residual about 1e-12) | [code/ax_independent.py](code/ax_independent.py), [logs/ax_independent.log](logs/ax_independent.log) |
| Theorem 12: no smooth equilibrium with field not identically zero near the axis on the exact computed tori | proof with exact rational determinant, 1e15 D in (-3898239143035, -3898239143034) | [code/axis_exact.py](code/axis_exact.py), [logs/axis_exact.log](logs/axis_exact.log), [code/axis_cert.py](code/axis_cert.py), [logs/axis_cert.log](logs/axis_cert.log) |
| Corollary 14: open dense set of prescribed foliations with the same conclusion | analytic proof | manuscript Section 9 |
| Section 10: computed surfaces miss (AX) by at most 0.25 % relative; column-normalized smallest singular value 2.8e-4 | floating-point diagnostic, not a proof | [code/ax_columns.py](code/ax_columns.py), [logs/ax_columns.log](logs/ax_columns.log) |

## Scope limits

- One file at one resolution; no convergence study.
- The certified object is the continuum reconstruction of field and transform from the stored coefficients, not DESC's own quadrature-based evaluation.
- Existence content of Theorem 3 comes from the known analytic solution; no existence result for a prescribed wall with free interior.
- Sup-norm field bounds give no control of magnetic islands; the transform crosses 6.
- Theorem 12 concerns exact numbers; its robustness margin is 1e-6 m per local Taylor coefficient.

## Formal verification

Lean 4 files in [lean/](lean/) formalise supporting steps only (sampling lemma with Bernstein assumed, field-error triangle inequality, final linear-algebra and Gronwall step). Not formalised: the axis identity, the angular existence result, the witness, all numerical bounds. Recorded log: [lean/lean-check.log](lean/lean-check.log); not rerun for this version.

## Replay

[code/replay.sh](code/replay.sh) reruns all proof computations and compares eight outputs byte for byte; one thread, 228.6 s including the floating-point checks, 150 MB, reading the bit-exact data export. Dependencies: [code/requirements.txt](code/requirements.txt); recorded environment [logs/versions.txt](logs/versions.txt). Checksums: [SHA256SUMS](SHA256SUMS).

## Provenance and status

AI-assisted research, internally checked (replay, independent reimplementation, positive control, adversarial audit), not peer reviewed. Author: Anonymous. Licences: [LICENSE.md](LICENSE.md).

## Key references

Landreman, arXiv:2609.26742 (exact family); Dudt and Kolemen 2020, doi:10.1063/5.0020743 (DESC); Grad 1967, doi:10.1063/1.1761965; Sengupta et al. 2024, doi:10.1017/S002237782400076X; Panici et al. 2025, doi:10.1017/S0022377825100901.

## Release

- Version 0.1.0-candidate, 2026-12-12. DOI [10.5281/zenodo.25135159](https://doi.org/10.5281/zenodo.25135159) (all versions: [10.5281/zenodo.25135158](https://doi.org/10.5281/zenodo.25135158)). Repository https://github.com/ipitchford/desc-stellarator-certificate. Page https://evidencepress.org/releases/desc-stellarator-certificate/
- Release records: [CITATION.cff](CITATION.cff), [.zenodo.json](.zenodo.json), prior-art, limitation and extension records [RESEARCH_GATES.json](RESEARCH_GATES.json), release replay [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), environment and CI tolerances [ENVIRONMENT.txt](ENVIRONMENT.txt), continuous integration [.github/workflows/verify.yml](.github/workflows/verify.yml).

## Not established

- Existence of an equilibrium for a prescribed wall with free interior surfaces; anything about other DESC files, other resolutions or convergence.
- A bound on DESC's own quadrature-based evaluation.
- Control of magnetic islands, stability, transport, free-boundary or coil response.
- A robustness margin for Theorem 12 beyond 1e-6 m per local Taylor coefficient; the computed surfaces miss (AX) by at most 0.25 % relative, so the obstruction is a near miss.
- Formal verification beyond the supporting Lean lemmas listed above (not recompiled for this release). No external peer review.
