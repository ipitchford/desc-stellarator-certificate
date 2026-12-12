#!/bin/bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"
out="$(mktemp -d "${TMPDIR:-/tmp}/desc-proof.XXXXXXXX")"
"$PY" code/identity.py > "$out/identity.json"
"$PY" code/maketables.py "$out/table" 768 512 512 > "$out/tables.txt"
"${CXX:-clang++}" -std=c++20 -O3 -fno-fast-math -fsanitize=undefined -fno-sanitize-recover=all -pthread code/grid.cpp -o "$out/grid"
"$out/grid" "$out/table" "${THREADS:-4}" > "$out/grid.txt"
"$PY" code/bounds.py "$out/grid.txt" "$out/tables.txt" > "$out/bounds.txt"
"$PY" code/profiles.py > "$out/profiles.txt"
"$PY" code/perturb.py > "$out/perturb.txt"
"$PY" code/axis_exact.py data/desc-h5-dump.json 6 > "$out/axis_exact.log"
"$PY" code/axis_cert.py data/desc-h5-dump.json > "$out/axis_cert.log"
echo "All arithmetic tests passed. Results were written to $out."
differs=0
for k in data/grid.txt data/identity.json logs/{tables,bounds,profiles,perturb}.txt logs/{axis_cert,axis_exact}.log; do
    if ! cmp -s "$k" "$out/${k##*/}"; then
      differs=1
      echo "Output differs or has no reference: $k"
    else
      echo "Matched $k"
    fi
done
if [[ $differs == 1 ]]; then echo "Inspect differences (for instance, software versions)." >&2; exit 2; fi
# Floating-point checks added in this version (evidence, not proofs; compare with logs/ by eye).
if [[ "${FLOAT_CHECKS:-1}" == 1 ]]; then
  "$PY" code/ax_independent.py > "$out/ax_independent.log"
  "$PY" code/ax_columns.py data/desc-h5-dump.json 64 > "$out/ax_columns.log"
  echo "Floating-point checks written to $out/ax_independent.log and $out/ax_columns.log."
fi
