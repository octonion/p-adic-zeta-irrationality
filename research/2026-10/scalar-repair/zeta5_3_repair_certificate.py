#!/usr/bin/env python3
"""Exact rational certificate for the scalar zeta_5(3) holonomy margin.

Python 3 standard library only.  This certifies numerical inequalities, not
Calegari's Eisenstein theorem, Buzzard's continuation theorem, or the scalar
arithmetic-holonomy theorem used in the accompanying mathematical note.
"""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt


def atan_interval(x: F, terms: int) -> tuple[F, F]:
    """Alternating Taylor series, with an exact next-term remainder bound."""
    if not 0 < x < 1 or terms < 1:
        raise ValueError("Require 0 < x < 1 and terms >= 1.")
    partial = sum(((-1) ** k * x ** (2*k + 1) / (2*k + 1)
                   for k in range(terms)), F(0))
    next_term = (-1) ** terms * x ** (2*terms + 1) / (2*terms + 1)
    return min(partial, partial + next_term), max(partial, partial + next_term)


def log5_interval(terms: int = 180) -> tuple[F, F]:
    """log(5) = 2 atanh(2/3), bounded above by a geometric tail."""
    x = F(2, 3)
    partial = 2 * sum((x ** (2*k + 1) / (2*k + 1)
                       for k in range(terms)), F(0))
    tail = 2*x**(2*terms + 1) / ((2*terms + 1)*(1-x*x))
    return partial, partial + tail


def sqrt3_interval(digits: int = 60) -> tuple[F, F]:
    scale = 10**digits
    floor = isqrt(3*scale*scale)
    assert floor*floor < 3*scale*scale < (floor+1)*(floor+1)
    return F(floor, scale), F(floor+1, scale)


def certify() -> dict[str, tuple[F, F]]:
    a_lo, a_hi = atan_interval(F(1, 5), 70)
    b_lo, b_hi = atan_interval(F(1, 239), 25)
    # Machin's identity pi = 16 atan(1/5) - 4 atan(1/239).
    p_lo, p_hi = 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo
    l_lo, l_hi = log5_interval()
    r_lo, r_hi = sqrt3_interval()
    assert 3 < p_lo < p_hi < 4
    # Delta = 9 log 5 - 45/4 - 3 pi/5 - 16 pi^2/75 + 4 pi sqrt(3)/25.
    lower = (9*l_lo - F(45, 4) - 3*p_hi/5 - 16*p_hi*p_hi/75
             + 4*p_lo*r_lo/25)
    upper = (9*l_hi - F(45, 4) - 3*p_lo/5 - 16*p_lo*p_lo/75
             + 4*p_hi*r_hi/25)
    width_lower = 3*l_lo - p_hi/5 - F(45, 16)
    width_upper = 3*l_hi - p_lo/5 - F(45, 16)
    assert F("0.11509370901972") < lower < upper < F("0.11509370901973")
    assert width_lower > 0
    return {"pi": (p_lo, p_hi), "log(5)": (l_lo, l_hi),
            "sqrt(3)": (r_lo, r_hi),
            "Lambda - 45/16": (width_lower, width_upper),
            "holonomy margin": (lower, upper)}


def decimal_text(x: F) -> str:
    with localcontext() as ctx:
        ctx.prec = 58
        return str(Decimal(x.numerator)/Decimal(x.denominator))


if __name__ == "__main__":
    for name, (lo, hi) in certify().items():
        print(f"{name}:\n  lower = {decimal_text(lo)}\n  upper = {decimal_text(hi)}")
    print("\nEXACT CERTIFICATE: 0.11509370901972 < margin < 0.11509370901973")
    print("EXACT CERTIFICATE: Lambda - 45/16 > 0")
    print("All assertions passed. Decimal displays are rounded; assertions use Fractions.")
