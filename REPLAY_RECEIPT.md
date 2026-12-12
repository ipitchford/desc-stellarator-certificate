# Replay receipt (release 0.1.0-candidate)

The approved package (47 files) was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T19:49:10Z to 2026-12-12T19:58:50Z, on an Apple-silicon computer running
macOS, with one thread (`THREADS=1`; `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set
to 1). `shasum -a 256 -c SHA256SUMS` passed before the run.

The commands of README.md were run as written: a virtual environment from CPython 3.14.7 (optimisation off,
`PYTHONOPTIMIZE` unset) with the pinned packages of `code/requirements.txt`, then
`PYTHON=.venv/bin/python THREADS=1 bash code/replay.sh` (Apple clang 21 for `grid.cpp`).

- `code/replay.sh` exited 0 in 319 s, including the floating-point checks, with peak memory 157 MB. Every arithmetic test passed and all
  eight proof outputs (`data/grid.txt`, `data/identity.json`, `logs/tables.txt`, `logs/bounds.txt`, `logs/profiles.txt`,
  `logs/perturb.txt`, `logs/axis_cert.log`, `logs/axis_exact.log`) were byte-identical to the recorded ones.
- The floating-point checks `code/ax_independent.py` and `code/ax_columns.py data/desc-h5-dump.json 64` (run by the same
  script) produced logs byte-identical to `logs/ax_independent.log` and `logs/ax_columns.log`.
- No package file changed during the run. `latexmk -norc -pdf -no-shell-escape -halt-on-error manuscript.tex` on a separate copy
  built the 21-page PDF, and its text was identical to the text of the approved PDF.

Negative controls, each on a separate extraction of the same package:

- With one recorded digit changed in `logs/bounds.txt` (the position bound dx 3453425428e-14 became 3453425429e-14), the
  comparison loop of `replay.sh` reported that output as different and exited 2.
- With the Theorem 3 bound `dx < 3.6e-5` tightened to `dx < 3.4e-5` in `code/bounds.py` (the certified value is 3.4534e-5),
  the script stopped with an assertion error and exit 1.

Optimisation mode: `identity.py`, `maketables.py`, `profiles.py`, `bounds.py`, `axis_exact.py` and `axis_cert.py` refuse to run
under `python -O`, so their assertions cannot be skipped. `perturb.py` has no such guard: under `-O` its four precondition
assertions would be skipped. Run it without `-O`, as `replay.sh` does; its output is in any case compared byte for byte with
`logs/perturb.txt`.

After the replay only the version and DOI on the title page of the paper (author line), the rebuilt PDF, the DOI paragraph of
README.md, AI_INDEX.md (extended), SHA256SUMS and these release records changed. No script, data file, figure or recorded output
changed. Timing lines are never compared.

The Lean files were not recompiled for this release; `lean/lean-check.log` is the log recorded when they were written.

GitHub CI (Linux) runs the digests, `code/replay.sh` and the floating-point checks on every push, as described in ENVIRONMENT.txt.
