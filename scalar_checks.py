"""Finite regression checks for AUDIT.md and SCALAR.md. Standard library."""

from fractions import Fraction as F
from math import comb, factorial as fac, prod
from itertools import permutations
import sys

if not __debug__:
    sys.exit("Run without -O")


def det(a):
    # Rational elimination. The leading principal minors here are nonzero.
    a = [list(map(F, row)) for row in a]
    d = 1
    for j, row in enumerate(a):
        assert row[j]
        d *= row[j]
        for i in range(j + 1, len(a)):
            c = a[i][j] / row[j]
            a[i] = [v - c * w for v, w in zip(a[i], row)]
    return d


# The formal monomials u*t^7 and -t^7 have distinct u-degrees.
ell, D = 7, 2
u = {0: 1, 4: 1}
specialized = {j + ell: v - int(j == 0) for j, v in u.items()}
n = min(k for k, v in specialized.items() if v % ell)
assert n == 11 and all(j % ell for j in range(n - D, n + 1))
terms = {3: 42, 2: 1, 1: 6}
assert sum(F(v, ell**e) for e, v in terms.items()) == 1
digits = [
    sum(v // ell ** (e - b) % ell for e, v in terms.items() if e >= b) % ell
    for b in (3, 2, 1)
]
assert digits == [0, 0, 6]
print("Specialization and lower-digit examples reproduced")

sizes = 0
for s in range(3, 30, 2):
    r, t = (s - 1) // 2, s - 1
    for j in range(t + 1):
        for k in range(j + 1):
            c = (-1) ** (j - k) * comb(j, k) * prod(range(s - j, s - k))
            assert c * prod(range(s - k, s)) == (-1) ** (k + j) * comb(j, k) * prod(
                range(s - j, s)
            )
    for h in range(1, r + 2):
        A = [[fac(t - i - j) for j in range(h)] for i in range(h)]
        alpha = t - 2 * h + 2
        assert det(A) == prod(fac(j) * fac(alpha + j) for j in range(h))
        # Leading cofactor in the eta term.
        B = [row[1:] for row in A[1:]]
        assert det(B) == prod(fac(j) * fac(alpha + j) for j in range(h - 1))
        sizes += 1
    for i in range(r + 1):
        for j in range(r + 1):
            assert (r - i) + (r - j) == t - (i + j)
            for k in range(i + j + 1):
                assert sum(comb(i, l) * comb(j, k - l) for l in range(k + 1)) == comb(
                    i + j, k
                )
print(
    "Hasse derivative, factorial determinant and Pascal checks:",
    sizes,
    "sizes across 14 weights",
)

# Symbolic differentiation in independent variables K_j.
cubic = {(0, 2, 4): 12, (0, 3, 3): -6, (1, 1, 4): -9, (1, 2, 3): 6, (2, 2, 2): -2}
expansion = {}
for p in permutations(range(3)):
    js = tuple(sorted(i + j for i, j in enumerate(p)))
    inv = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
    expansion[js] = expansion.get(js, 0) + 3456 * (-1) ** inv * prod(
        F(fac(4 - j), 24) for j in js
    )
assert expansion == cubic
deriv = {}
for js, c in cubic.items():
    for i in range(3):
        key = tuple(sorted(v + (i == j) for j, v in enumerate(js)))
        deriv[key] = deriv.get(key, 0) + c
assert {j: c for j, c in deriv.items() if c} == {(0, 2, 5): 12, (1, 1, 5): -9}
print("Weight-five cubic and derivative verified")


# Independent coefficient test motivated by octonion/p-adic-zeta-irrationality#1.
# The constant eta is a formal test input, never a claimed zeta value.
def sigma(n, k):
    return sum(F(d) ** k for d in range(1, n + 1, 2) if n % d == 0)


def defect(row, n):
    return row[n] - (row[n // 17] / 17**5 if n % 17 == 0 else 0)


E = [F(-7, 240)] + [sigma(n, 3) for n in range(1, 61)]
J = [F(0)] + [sigma(n, -5) for n in range(1, 61)]
assert all(defect(J, n).denominator % 17 for n in range(1, 61))
for eta in (0, 1):
    K = [F(eta)] + J[1:]
    H = [sum(E[j] * K[n - j] for j in range(n + 1)) for n in range(61)]
    full = []
    for n in range(1, 61):
        v = 17**5 * defect(H, n)
        assert v.denominator % 17
        if v.numerator % 17:
            full.append(n)
    print(
        "eta",
        eta,
        "exceptions to full depth from 17 to 60:",
        sorted(set(range(17, 61)) - set(full)),
    )
    assert full == [n for n in range(17, 61) if eta or n % 17]
