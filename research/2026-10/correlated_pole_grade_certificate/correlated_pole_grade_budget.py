#!/usr/bin/env python3
"""Exact budgets for the higher-Hasse-contact pole-grade bound.

This verifies arithmetic formulas only, not the formal-integral/analytic
hypotheses or any irrationality conclusion. All integrations and stationary
point tests use fractions.Fraction. The optimization interval is [1,m]; an
endpoint xi=1 is a limiting value, since applications require xi>1.
"""
from __future__ import annotations
import json
from fractions import Fraction as F
from pathlib import Path
from zeta_profile_budget_certificate import Packet, reference_cases


def capacities(packet: Packet, x: F) -> tuple[F, ...]:
    c = F(packet.prime + 1, 12)
    return tuple(F(kappa) - (a - 1) * sum(
        (max(F(0), 1 - (s - a + 1) * c * x)
         for s in packet.weights if s >= a), F(0))
        for a, kappa in enumerate(packet.kappa, start=1))


def contact_integrand(packet: Packet, x: F) -> F:
    return sum((min(F(packet.m) - x, z) for z in capacities(packet, x)), F(0))


def breakpoints(packet: Packet) -> list[F]:
    m, c = packet.m, F(packet.prime + 1, 12)
    base = {F(1), F(m)}
    for j in range(1, max(packet.weights)):
        v = 1 / (j * c)
        if 1 < v < m:
            base.add(v)
    base_sorted = sorted(base)
    all_breaks = set(base)
    # Within each base interval every capacity is affine. Include every
    # crossing with the affine scalar-tail capacity m-x.
    for lo, hi in zip(base_sorted, base_sorted[1:]):
        left, right = capacities(packet, lo), capacities(packet, hi)
        for u, v in zip(left, right):
            slope = (v - u) / (hi - lo)
            intercept = u - slope * lo
            if slope != -1:
                root = (m - intercept) / (slope + 1)
                if lo < root < hi:
                    all_breaks.add(root)
    return sorted(all_breaks)


def contact_tail(packet: Packet, xi: F) -> F:
    points = [xi] + [z for z in breakpoints(packet) if z > xi]
    return sum(((hi-lo) * (contact_integrand(packet, lo)
                         + contact_integrand(packet, hi)) / 2
                for lo, hi in zip(points, points[1:])), F(0))


def evaluate(packet: Packet, xi: F) -> dict[str, F]:
    source, old_tail, old_tau = packet.evaluate(xi)
    tail = contact_tail(packet, xi)
    assert tail <= old_tail
    return dict(source=source, old_tail=old_tail, contact_tail=tail,
                saving=old_tail-tail,
                tau=2*(source+tail)/packet.m**2, old_tau=old_tau)


def full_source(packet: Packet, xi: F) -> F:
    c = F(packet.prime + 1, 12)
    savings = F(0)
    for s in packet.weights:
        for j in range(1, s):
            d = j*c
            J = xi-d*xi*xi/2 if d*xi <= 1 else 1/(2*d)
            savings += (s-j)*J
    return packet.Q*xi-savings


def full_evaluate(packet: Packet, xi: F) -> F:
    return 2*(full_source(packet,xi)+contact_tail(packet,xi))/packet.m**2


def minimum(packet: Packet) -> dict[str, object]:
    c = F(packet.prime + 1, 12)
    knots = breakpoints(packet)
    candidates = set(knots)
    for lo, hi in zip(knots, knots[1:]):
        f_lo, f_hi = contact_integrand(packet, lo), contact_integrand(packet, hi)
        fslope = (f_hi-f_lo)/(hi-lo)
        fintercept = f_lo-fslope*lo
        mid = (lo+hi)/2
        sslope = packet.B*c if c*mid < 1 else F(0)
        sintercept = F(packet.Q-packet.B) if c*mid < 1 else F(packet.Q)
        slope, intercept = sslope-fslope, sintercept-fintercept
        if slope:
            root = -intercept/slope
            if lo < root < hi:
                candidates.add(root)
    best = min(candidates, key=lambda x: evaluate(packet,x)['tau'])
    e = evaluate(packet,best)
    old = packet.minimum()
    oldxi = F(old['xi_exact'])
    at_old = evaluate(packet,oldxi)
    full_candidates = set(knots)
    for lo,hi in zip(knots,knots[1:]):
        mid=(lo+hi)/2
        f_lo,f_hi=contact_integrand(packet,lo),contact_integrand(packet,hi)
        fslope=(f_hi-f_lo)/(hi-lo)
        fintercept=f_lo-fslope*lo
        sslope=F(0)
        sintercept=F(packet.Q)
        for s in packet.weights:
            for j in range(1,s):
                if j*c*mid < 1:
                    sslope += (s-j)*j*c
                    sintercept -= s-j
        slope,intercept=sslope-fslope,sintercept-fintercept
        if slope:
            root=-intercept/slope
            if lo<root<hi:
                full_candidates.add(root)
    fullbest=min(full_candidates,key=lambda x: full_evaluate(packet,x))
    return dict(prime=packet.prime, weights=packet.weights, m=packet.m,
                full_contact_xi_exact=str(fullbest),
                full_contact_attained_in_open_interval=1<fullbest<packet.m,
                full_contact_minimum_tau_exact=str(full_evaluate(packet,fullbest)),
                full_contact_minimum_tau_decimal=float(full_evaluate(packet,fullbest)),
                xi_exact=str(best), attained_in_open_interval=1 < best < packet.m,
                minimum_tau_contact_exact=str(e['tau']),
                minimum_tau_contact_decimal=float(e['tau']),
                large_prime_saving_at_new_xi_exact=str(e['saving']),
                old_minimum_tau_exact=old['minimum_tau_tail_exact'],
                old_minimizing_xi_exact=str(oldxi),
                gain_at_old_xi_exact=str(at_old['saving']),
                normalized_gain_at_old_xi_exact=str(2*at_old['saving']/packet.m**2),
                note='Arithmetic bounds only; no irrationality certificate.')

if __name__ == '__main__':
    results = [minimum(packet) for packet in reference_cases()]
    # Independent closed-form checks for p=2 and S={3,5} at xi=2:
    packet = Packet(2,(3,5))
    assert evaluate(packet,F(2))['saving'] == F(2)
    assert evaluate(packet,F(2))['tau'] == F(13,3)
    assert full_evaluate(packet,F(2)) == F(1018,243)
    assert full_evaluate(Packet(2,(3,)),F(6,5)) == F(1439,600)
    print(json.dumps(results,indent=2))
