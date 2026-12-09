#!/usr/bin/env python3
"""Exact rational checker for the WINDOW-FREE TAIL UPPER BOUND.

This is not an irrationality certificate. It optimizes a proposed, explicitly
stated finite-place upper bound; the modular formal-integral and analytic
comparison hypotheses remain separate mathematical obligations.

For distinct odd weights s >= 3, set
  m = 1 + sum(s), Q = sum(s*s), B = sum(s-1),
  kappa[a] = sum(s for s >= a), c = (p+1)/12,
  J(x) = integral_0^x max(0, 1-c*t) dt,
  L_tail(x) = sum_a ((m-x)^2 - max(0,m-x-kappa[a])^2)/2,
  tau_tail(x) = 2*(x*Q - B*J(x) + L_tail(x))/m^2.
The function is piecewise quadratic and convex. Every breakpoint and every
stationary point is tested using fractions.Fraction, without floating-point
optimization. Decimal displays are informational only.

Usage:
  python zeta_profile_budget_certificate.py
  python zeta_profile_budget_certificate.py --prime 2 --weights 3 5 7
"""
from __future__ import annotations
import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from typing import Iterable

GENUS_ZERO_PRIMES = frozenset((2, 3, 5, 7, 13))

@dataclass(frozen=True)
class Packet:
    prime: int
    weights: tuple[int, ...]

    def __post_init__(self) -> None:
        if self.prime not in GENUS_ZERO_PRIMES:
            raise ValueError('This checker uses the genus-zero Hasse formula only.')
        if not self.weights or any(s < 3 or s % 2 == 0 for s in self.weights):
            raise ValueError('Weights must be odd integers at least 3.')
        if len(set(self.weights)) != len(self.weights):
            raise ValueError('Weights must be distinct.')

    @property
    def m(self) -> int:
        return 1 + sum(self.weights)

    @property
    def Q(self) -> int:
        return sum(s*s for s in self.weights)

    @property
    def B(self) -> int:
        return sum(s-1 for s in self.weights)

    @property
    def kappa(self) -> tuple[int, ...]:
        freq = [0] * (max(self.weights) + 2)
        for s in self.weights:
            freq[s] += s
        for a in range(len(freq)-2, 0, -1):
            freq[a] += freq[a+1]
        return tuple(freq[1:-1])

    def J(self, x: F) -> F:
        c = F(self.prime+1, 12)
        return x-c*x*x/2 if c*x <= 1 else 1/(2*c)

    def evaluate(self, x: F) -> tuple[F, F, F]:
        if not F(1) <= x <= self.m:
            raise ValueError('The closed optimization interval is [1,m].')
        u = self.m-x
        tail = sum(((u*u-max(F(0),u-r)**2)/2 for r in self.kappa), F(0))
        source = self.Q*x-self.B*self.J(x)
        return source, tail, 2*(source+tail)/self.m**2

    def minimum(self) -> dict[str, object]:
        m, c, rho = self.m, F(self.prime+1, 12), self.kappa
        breaks = {F(1), F(m)}
        breaks.update(F(m-r) for r in rho if 1 < m-r < m)
        if 1 < 1/c < m:
            breaks.add(1/c)
        knots = sorted(breaks)
        candidates = set(knots)
        for lo, hi in zip(knots, knots[1:]):
            mid = (lo+hi)/2
            uncapped = sum(m-mid < r for r in rho)
            capped_sum = sum(r for r in rho if m-mid >= r)
            slope = F(uncapped)
            intercept = F(self.Q-uncapped*m-capped_sum)
            if c*mid < 1:
                slope += self.B*c
                intercept -= self.B
            if slope:
                root = -intercept/slope
                if lo < root < hi:
                    candidates.add(root)
        best = min(candidates, key=lambda x: self.evaluate(x)[2])
        source, tail, tau = self.evaluate(best)
        return {
            'prime': self.prime, 'weights': list(self.weights), 'rank_coefficient_m': m,
            'xi_exact': str(best), 'attained_in_open_interval': 1 < best < m,
            'source_cost_exact': str(source), 'tail_cost_exact': str(tail),
            'minimum_tau_tail_exact': str(tau), 'decimal_display': float(tau),
            'interpretation': 'Window-free arithmetic upper bound, not an irrationality certificate.'
        }

def reference_cases() -> Iterable[Packet]:
    return (
        Packet(2, (3,)), Packet(5, (3,)), Packet(2, (3,5)),
        Packet(2, tuple(range(3,30,2))), Packet(2, tuple(range(101,120,2))),
    )

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime', type=int)
    parser.add_argument('--weights', nargs='+', type=int)
    args = parser.parse_args()
    if (args.prime is None) != (args.weights is None):
        parser.error('--prime and --weights must be supplied together.')
    try:
        packets = reference_cases() if args.prime is None else (Packet(args.prime,tuple(args.weights)),)
        output = [packet.minimum() for packet in packets]
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(output, indent=2))

if __name__ == '__main__':
    main()
