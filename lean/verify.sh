#!/bin/bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
mathlib="$(cd "${1:?Supply the pinned mathlib checkout directory}" && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/sampling.XXXXXXXX")"
export LEAN_NUM_THREADS=3
cd "$mathlib"
rev="$(git rev-parse HEAD)"
test "$rev" = "520045ab14e26149ee970e2e617ca04b09bde5d6"
echo "Mathlib $rev"
lean --version
(cd "$src" && shasum -a 256 Sampling.lean TensorGrid.lean FieldError.lean Matched.lean)
echo "Checking Sampling.lean"
lake env lean -R "$src" -o "$build/Sampling.olean" "$src/Sampling.lean"
echo "Checking TensorGrid.lean"
LEAN_PATH="$build" lake env lean "$src/TensorGrid.lean"
echo "Checking FieldError.lean"
lake env lean "$src/FieldError.lean"
echo "Checking Matched.lean"
lake env lean "$src/Matched.lean"
echo "Checking Vanishing.lean"
(cd "$src" && shasum -a 256 Vanishing.lean)
lake env lean "$src/Vanishing.lean"
echo "All checks exited 0."
