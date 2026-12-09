#!/usr/bin/env python3
"""Outward-rounded integer interval arithmetic for the zeta_3(5) audit.

The numerical enclosure routines are extracted from the user's earlier
fixed-point verifier, with no old arithmetic-type or irrationality claims.
All operations are exact integers at scale 10^90.
"""
from __future__ import annotations

from fractions import Fraction
from math import isqrt
from typing import Dict, Iterable, Tuple

PRECISION_DIGITS = 90
PRINT_DIGITS = 60
SCALE = 10**PRECISION_DIGITS
# The power-series loops stop once the rigorous next-term/tail enclosure is at
# most this many units of 1/SCALE.  The final interval widths are still far
# below 10^(-70), while the smallest margin is > 10^(-1).
SERIES_STOP_UNITS = 1000

Interval = Tuple[int, int]


def floor_div(a: int, b: int) -> int:
    assert b > 0
    return a // b


def ceil_div(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


def interval_fraction(q: Fraction) -> Interval:
    return (
        floor_div(SCALE * q.numerator, q.denominator),
        ceil_div(SCALE * q.numerator, q.denominator),
    )


def interval_add(x: Interval, y: Interval) -> Interval:
    return x[0] + y[0], x[1] + y[1]


def interval_sub(x: Interval, y: Interval) -> Interval:
    return x[0] - y[1], x[1] - y[0]


def interval_mul(x: Interval, y: Interval) -> Interval:
    products = (
        x[0] * y[0],
        x[0] * y[1],
        x[1] * y[0],
        x[1] * y[1],
    )
    return floor_div(min(products), SCALE), ceil_div(max(products), SCALE)


def interval_mul_int(x: Interval, n: int) -> Interval:
    if n >= 0:
        return x[0] * n, x[1] * n
    return x[1] * n, x[0] * n


def interval_mul_fraction(x: Interval, q: Fraction) -> Interval:
    n, d = q.numerator, q.denominator
    if n >= 0:
        return floor_div(x[0] * n, d), ceil_div(x[1] * n, d)
    return floor_div(x[1] * n, d), ceil_div(x[0] * n, d)


def positive_interval_mul_rational(x: Interval, n: int, d: int) -> Interval:
    """Multiply a nonnegative interval by the nonnegative rational n/d."""
    assert 0 <= x[0] <= x[1]
    assert n >= 0 and d > 0
    return floor_div(x[0] * n, d), ceil_div(x[1] * n, d)


def sqrt_fraction_bounds(q: Fraction) -> Interval:
    """Rigorous SCALE-fixed-point enclosure of sqrt(q), q >= 0."""
    assert q >= 0
    scaled_floor = (q.numerator * SCALE * SCALE) // q.denominator
    root = isqrt(scaled_floor)
    # The isqrt of floor(q*SCALE^2) already gives the lower endpoint; these
    # checks make the intended exact inequalities explicit.
    while (root + 1) ** 2 * q.denominator <= q.numerator * SCALE * SCALE:
        root += 1
    while root**2 * q.denominator > q.numerator * SCALE * SCALE:
        root -= 1
    if root**2 * q.denominator == q.numerator * SCALE * SCALE:
        return root, root
    return root, root + 1


def atan_rational_bounds(num: int, den: int) -> Interval:
    """Rigorous enclosure of atan(num/den) for 0 <= num/den < 1."""
    assert 0 <= num < den
    if num == 0:
        return 0, 0

    term = (
        floor_div(SCALE * num, den),
        ceil_div(SCALE * num, den),
    )
    partial: Interval = (0, 0)
    k = 0
    plus = True

    while True:
        partial = interval_add(partial, term) if plus else interval_sub(partial, term)

        # t_{k+1} = t_k * z^2 * (2k+1)/(2k+3), where
        # t_k = z^(2k+1)/(2k+1).
        factor_num = num * num * (2 * k + 1)
        factor_den = den * den * (2 * k + 3)
        next_term = positive_interval_mul_rational(term, factor_num, factor_den)

        if next_term[1] <= SERIES_STOP_UNITS:
            # Alternating-series remainder has the sign of the next term and
            # absolute value at most that term.
            if plus:  # the next term is negative
                return partial[0] - next_term[1], partial[1]
            return partial[0], partial[1] + next_term[1]

        term = next_term
        plus = not plus
        k += 1
        if k > 1_000_000:
            raise RuntimeError("atan series failed to converge")


def log_integer_bounds(p: int) -> Interval:
    """Rigorous enclosure of log(p), p >= 2."""
    assert p >= 2
    num, den = p - 1, p + 1
    term = (
        floor_div(SCALE * num, den),
        ceil_div(SCALE * num, den),
    )
    partial: Interval = (0, 0)
    k = 0

    while True:
        partial = interval_add(partial, term)
        factor_num = num * num * (2 * k + 1)
        factor_den = den * den * (2 * k + 3)
        next_term = positive_interval_mul_rational(term, factor_num, factor_den)

        # The remaining positive terms have successive ratio < z^2.
        tail_upper = ceil_div(
            next_term[1] * den * den,
            den * den - num * num,
        )
        if tail_upper <= SERIES_STOP_UNITS:
            return 2 * partial[0], 2 * (partial[1] + tail_upper)

        term = next_term
        k += 1
        if k > 1_000_000:
            raise RuntimeError("atanh series failed to converge")


def pi_bounds() -> Interval:
    a = atan_rational_bounds(1, 5)
    b = atan_rational_bounds(1, 239)
    return interval_sub(interval_mul_int(a, 16), interval_mul_int(b, 4))


def acos_fraction_bounds(x: Fraction) -> Interval:
    assert 0 < x < 1
    t = sqrt_fraction_bounds((1 - x) / (1 + x))
    lower_atan = atan_rational_bounds(t[0], SCALE)
    upper_atan = atan_rational_bounds(t[1], SCALE)
    return 2 * lower_atan[0], 2 * upper_atan[1]


def euler_phi(n: int) -> int:
    result = n
    x = n
    q = 2
    while q * q <= x:
        if x % q == 0:
            while x % q == 0:
                x //= q
            result -= result // q
        q += 1
    if x > 1:
        result -= result // x
    return result

