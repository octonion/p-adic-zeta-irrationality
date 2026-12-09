# ζ₂(9): exact reductions and finite experiments

Read **RESEARCH_NOTE.md** first. This package does **not** prove irrationality. It includes a correction to the previous denominator experiment, odd-dilation projectors, a growing polynomial-contact construction, target-only Hankel determinants, and exact finite nonvanishing certificates.

## Requirements
Python 3.11 or newer and SymPy. All rational arithmetic uses `fractions.Fraction` or exact SymPy integers/rationals. Printed logarithms are ordinary floating-point summaries and are not interval certificates.

## Main verification
```sh
python -m pip install sympy
python verify_all.py
```
The verification runs independently reconstructed scalar identities, the explicit two-pole contact example, eleven stored modular certificates (ten ζ₂(9) prototypes and one ζ₂(7) benchmark), one newly recomputed 13-by-13 Hankel determinant, the n=3 growing contact determinant, and saturation/index checks.

## Main source files
`research_engine.py`, `shift_corrected.py`, `verify_shift.py`: corrected scalar construction and independent checks.

`polynomial_contact.py`, `growing_contact.py`: exact local-contact equations and growing pure ζ₂(9) matrices.

`saturate_contact.py`, `contact_2adic_bound.py`: saturated integer kernels, exact indices and sufficient 2-adic bounds.

`hankel_engine.py`, `verify_hankel.py`: pure target moment matrices, exact determinant polynomials and modular certificates.

`dilation_filter.py`: constant-coefficient odd-dilation elimination.

`search_eight_blocks.py`, `collar_hankel.py`: exploratory construction searches. Their finite margins are not asymptotic theorems.

The old buggy script and its numerical table are intentionally not included. Public mathematical sources and precise remaining proof obligations are recorded in RESEARCH_NOTE.md. No public repository was changed and no paper was submitted.
