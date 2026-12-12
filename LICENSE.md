# Licences

## Text, figures, recorded outputs and documentation: CC0 1.0

To the extent possible under law, the author (Anonymous) has waived all copyright and related or neighbouring rights to the manuscript, its figures, the recorded outputs in `logs/`, `data/grid.txt`, `data/identity.json` and the documentation in this package. Full legal text: <https://creativecommons.org/publicdomain/zero/1.0/legalcode>.

## Code: MIT

The Python, C++, shell and Lean files in `code/` and `lean/` are released under the MIT licence (`licences/MIT.txt`), copyright (c) 2026 Anonymous. Anyone may also treat them as covered by the CC0 waiver above.

## Third-party data

`data/desc-h5-dump.json` is a bit-exact text export of the numeric datasets of the DESC output file from the `analytic_3d_equilibria` repository (revision `c97fbcd`), copyright (c) 2026 Matt Landreman, distributed under the MIT licence reproduced in `data/LICENSE`. That notice must be kept with the file. The CC0 waiver above does not apply to it.

## Third-party software

No third-party code is included. The scripts use python-flint, SymPy, mpmath, NumPy, Matplotlib, the HDF5 command-line tools (only to regenerate the data export) and a C++ compiler, which users install separately under their own licences. The Lean files depend on Lean 4 and mathlib (Apache 2.0), which are not redistributed.

## Fonts embedded in the PDF

- Latin Modern (text and mathematics): GUST Font License, `licences/GUST-FONT-LICENSE.txt`.
- AMSFonts (blackboard-bold symbols): SIL Open Font License 1.1, <https://openfontlicense.org>.
- DejaVu Sans and STIX (figure labels, embedded by Matplotlib): Bitstream Vera / DejaVu licence, <https://dejavu-fonts.github.io/License.html>, and SIL Open Font License 1.1.
