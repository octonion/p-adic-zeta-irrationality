# Higher Hasse contact and the irrationality of zeta_3(5)

Research draft after a source-level audit, 7 October 2026.
Author of the draft: Christopher D. Long.

## Status

The draft gives a proof of the irrationality of the single value zeta_3(5),
in Calegari's Kubota--Leopoldt normalization. The proof survived this audit
after replacement of the former abstract frame/source comparisons by an
explicit six-function scalar construction. It is an unrefereed research
draft, not a proof-assistant formalization or an independent referee report.

No result for the former 22-value list, the large counting tables, or a
density-one/transcendence extension is asserted here.

## Contents

- `zeta3_5_hasse_contact.tex`: complete self-contained LaTeX source, including
  bibliography and a precise list of the external theorems used.
- `zeta3_5_hasse_contact.pdf`: compiled 14-page draft.
- `AUDIT.md`: scope, mathematical changes, checks, and remaining review limits.
- `certificate/`: standard-library Python verifiers and their exact outputs.
- `SHA256SUMS`: checksums of the delivered files.

## Compile

Use a standard TeX Live or MiKTeX installation with the packages declared in
the source. No external images or bibliography database is needed.

```sh
pdflatex -interaction=nonstopmode -halt-on-error zeta3_5_hasse_contact.tex
pdflatex -interaction=nonstopmode -halt-on-error zeta3_5_hasse_contact.tex
```

## Rerun the finite checks

Python 3.10 or later is sufficient; no third-party packages are used.
Do not run with `-O`, because assertions are part of the verifier.

```sh
python3 certificate/verify_all.py
```

The driver reruns the exact symbolic identities, the integer-interval
margin calculation, the native contact tests, and the scalar matrix tests.
It checks equality with the archived JSON outputs. A mismatch or failed
assertion returns a nonzero exit code.

The finite computations do not prove the infinite lattice estimates,
analytic continuation, functional independence, or the external holonomy
theorems. Those are separate mathematical arguments in the draft.

## Main arithmetic values

For xi = 1001/1000:

```
small-prime index coefficient S = 10987801/600000
large-prime coefficient L       = 2553103993/42000000
arithmetic type (S+L)/18         = 3322250063/756000000
```

At complex height Y = 1/10 the limiting-radius contradiction margin lies
strictly between 0.3463182814715660749834173369459867629 and
0.3463182814715660749834173369459867630.
Already on the strict closed 3-adic disc of radius 3^(599/100), the margin
is greater than 0.2913876670. The strict-disc check avoids reliance on
analyticity at the boundary radius 3^6.

## Verify file integrity

From this directory, before rerunning or editing files:

```sh
sha256sum -c SHA256SUMS
```
