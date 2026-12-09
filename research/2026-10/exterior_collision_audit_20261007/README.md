# Exterior collision audit

Read `PROOF_NOTE.md` for the exact rational-shear rank theorem, its proof,
the native Hasse application, and the scope limitations.

Run:

```bash
python check_exterior_collision.py
```

The program uses the Python standard library only and writes `results.json`.
The retained result has 476 exact finite checks. These are algebraic
certificates, not irrationality or asymptotic scalar-profile certificates.
