# p-adic zeta: scalar Hankel and polynomial-method research

Research package dated 22 October 2026. **No new individual irrationality is claimed.**

Start with `SCALAR_HANKEL_AND_POLYNOMIAL_METHOD.md`. It contains proofs of the
auxiliary identities, the LCM staircase theorem, the scalar contact factorization,
the scope of the finite experiments, and the unresolved global proof obligations.

## Reproduce the certificates

Python 3 with SymPy is needed for the two independent verification programs:

```sh
python3 verify_transfer_identities.py
python3 affine_polynomial_certificate.py
```

The arithmetic experiments use only the Python standard library:

```sh
python3 scalar_smith.py --case 5 5 12 17 --eta 1
python3 primitive_enlargement.py --case 5 5 12 17 --eta 1 --max-k 4
python3 transvectant_packet.py --case 5 5 12 17 --eta 1 --orders 2 4
python3 transvectant_packet.py --case 5 5 12 17 --eta 1 --orders 2 4 --cubic
```

The experiment programs require an auxiliary prime ell > s, ell != p, and a jet
truncation N < ell^2. The repeated-primitive script tests a naive integration
ladder; it does not claim to implement Yi's complete primitive-frame construction.
The JSONL files store finite exact results. Printed decimal normalized costs are
for comparison only and do not certify an asymptotic arithmetic type.

`verification_output.txt` and `affine_polynomial_output.json` record the independent
checks run in this session. All auxiliary proofs in the note should still receive
independent mathematical review before being used in a submission.
