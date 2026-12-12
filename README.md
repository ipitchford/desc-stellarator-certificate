# How close is a stellarator computation to an exact equilibrium?

A rigorous error certificate for one three-dimensional DESC benchmark, and a proof that its exact computed surfaces cannot carry an active magnetic core.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25135159](https://doi.org/10.5281/zenodo.25135159) (all versions: [10.5281/zenodo.25135158](https://doi.org/10.5281/zenodo.25135158)). Repository <https://github.com/ipitchford/desc-stellarator-certificate>; page <https://evidencepress.org/releases/desc-stellarator-certificate/>.

Start with the [paper](manuscript.pdf) (source: [manuscript.tex](manuscript.tex)). Pages 3-5 explain the question in plain language and list every claim with how it was checked.

## What the package shows

Stellarator equilibria are computed by codes such as DESC, which assume nested magnetic flux surfaces and drive a force residual towards zero. For one archived DESC solution, Landreman's sheared analytic benchmark ("configuration A"), an exact solution is known. This package proves, with exact and interval arithmetic:

1. **Distance to the exact solution (Theorem 3).** The whole computed solid torus, including the magnetic axis, can be matched surface by surface to the exact solution with positions within 65 micrometres, magnetic field within 0.18 millitesla and rotational transform within 1.21e-4. The stored pressure, flux and current profiles separately match the exact ones (this second group checks the benchmark set-up, not the solver). Worst-case budgets for perturbed inputs are given (Theorem 8).
2. **No active core on the exact computed surfaces (Theorem 12).** If every computed interior surface is kept exactly, any smooth equilibrium on them has zero field on a tube about the axis. The proof uses an axis identity (AX) and an exact rational determinant.
3. **How nearly compatible the surfaces are (Section 10).** The identity (AX) holds on the exact solution to about 1e-12 relative accuracy in three coordinate charts, and fails on the computed surfaces by at most 0.25%. The obstruction is a rigorous but delicate fact about exact numbers, not evidence of a poor solution.

Not claimed: existence for a prescribed wall with free interior surfaces, stability, transport, island control, free-boundary or coil-response results, or anything about other files.

## Rerun the computations

Requirements: a little-endian machine, Python 3.14 with the packages in [code/requirements.txt](code/requirements.txt), and a C++20 compiler with signed 128-bit integers and the undefined-behaviour sanitizer. Recorded versions are in [logs/versions.txt](logs/versions.txt).

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
.venv/bin/python -m pip install -r code/requirements.txt
PYTHON=.venv/bin/python THREADS=1 bash code/replay.sh
~~~

The script writes to a temporary directory, aborts on any failed proof bound, compares the eight proof outputs byte for byte with the recorded ones (exit code 2 on a difference), and then runs the two floating-point checks. Measured on a 2026 Apple-silicon laptop with one thread, reading the text export: the whole script took 3 min 49 s (228.6 s) with 150 MB peak memory; all eight proof outputs were byte-identical to the recorded ones and both floating-point logs were identical too. Of this, the positive control `ax_independent.py` takes about 71 s and the diagnostic `ax_columns.py` under 1 s. Set `FLOAT_CHECKS=0` to skip the floating-point checks.

Individual steps:

| Command | Role | Status |
|---|---|---|
| `code/identity.py` | exact residual numerators of the analytic witness | proof input |
| `code/maketables.py`, `code/grid.cpp`, `code/bounds.py` | interval enclosures over the whole solid torus | proof |
| `code/profiles.py` | exact-solution flux, current and transform series | proof |
| `code/perturb.py` | perturbation budgets (Table 4) | proof |
| `code/axis_exact.py data/desc-h5-dump.json 6` | exact rational four-point determinant and Taylor-coefficient robustness | proof |
| `code/axis_cert.py data/desc-h5-dump.json` | Fourier-moment determinant, independent implementation | proof |
| `code/ax_independent.py` | positive control: (AX) on the exact witness in three charts | floating point |
| `code/ax_columns.py data/desc-h5-dump.json 64` | axis compatibility diagnostic (any DESC file, after export with `desc_data.py`) | floating point |
| `code/figures.py data/desc-h5-dump.json logs/ax_columns.log OUTDIR` | the three figures | illustration |
| `code/desc_data.py` | reader for the data export; `export` and `verify` regenerate and check it from the upstream HDF5 file (needs `h5dump`) | data provenance |
| `code/exploratory.py` | floating-point estimates and the trial-polynomial fit | exploration |

In `logs/axis_exact.log` the robustness enclosure is first printed as an abbreviated ball (`[+/- 6.22e-3]`), which looks as if it contains zero; the next line gives its endpoints, both negative, and those are the certified result.

`ax_independent.py` also accepts a DESC file as an argument; that route uses numerical differentiation and is very slow, and `ax_columns.py` replaces it. `ax_columns.py` reads pressure and current profiles stored as power series in the normalized flux; other profile types need small changes.

To rebuild the PDF: `latexmk -pdf manuscript.tex` (figures are in `figures/`).

## Data

The certified object is the DESC output file `sheared_iota/20260912-02_analytic_3D_equilibrium_with_sheared_iota_desc.h5` from <https://github.com/landreman/analytic_3d_equilibria/tree/c97fbcdd879206e0cfee6ad6e885ae0b13e215e8/sheared_iota> (repository revision `c97fbcdd879206e0cfee6ad6e885ae0b13e215e8`), SHA-256 `cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f`, copyright (c) 2026 Matt Landreman, MIT licence ([data/LICENSE](data/LICENSE)).

This package ships it as [data/desc-h5-dump.json](data/desc-h5-dump.json): every 64-bit float and integer dataset (70 datasets, 19,982 values) dumped with `h5dump -b LE`, floats written as exact hexadecimal (`float.hex`). String and enumeration metadata are omitted; no script reads them. All scripts read the data through `code/desc_data.py`, which checks the export's SHA-256 (`c285895a0812b0746e2b1cd2466101ed4c9af45421114decf370f173372d68bb`). The two axis logs print the h5dump version and the HDF5 SHA-256 recorded in the export, so they stay byte-identical to runs on the original file. To rebuild or check the export from the upstream file:

~~~sh
python code/desc_data.py export UPSTREAM.h5 data/desc-h5-dump.json
python code/desc_data.py verify UPSTREAM.h5 data/desc-h5-dump.json   # every value, bit for bit
~~~

The certificate reads the stored values as exact numbers; it does not rerun the solver.

## Lean

The files in `lean/` (Lean 4.32.1, mathlib commit `520045ab14e26149ee970e2e617ca04b09bde5d6`; run `bash lean/verify.sh /path/to/mathlib4`) formalise supporting steps only: the one-variable sampling lemma with Bernstein's inequality as a hypothesis, the field-error triangle inequality given an exact reference, and the final linear-algebra and Gronwall step of the field-free-core argument. The axis identity, the angular existence result, the exact witness and every numerical bound are not formalised. The recorded log [lean/lean-check.log](lean/lean-check.log) dates from when the files were written; the Lean check was not rerun for this version.

## Verification status

The research was carried out with AI assistance and checked internally: the proof computations were replayed, the axis functions were reimplemented independently, the identity (AX) was tested on the exact solution, and both main theorems received an adversarial audit. The work has not been peer reviewed. See [LICENSE.md](LICENSE.md) for licences (text CC0-1.0, code MIT, data MIT upstream).
