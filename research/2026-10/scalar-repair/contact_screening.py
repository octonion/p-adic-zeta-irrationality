#!/usr/bin/env python3
"""Exploratory, NOT a proof of new p-adic zeta irrationalities.

Screen the *hypothetical* general-prime higher-Hasse-contact scalar-lattice
ansatz. Its only established implementation in our archive is p=3,s=5;
for other pairs all arithmetic/analytic theorem hypotheses need proofs.

Arithmetic integral and tau are exact rational; complex energy maximization
is ordinary floating-point reconnaissance, not an interval certificate.
"""
from fractions import Fraction as F
from math import pi, log, acos, sqrt, gcd


def integrate_piecewise_linear_minimum(s, h, xi):
    """L=integral_xi^(s+1) sum_{a=1}^s min(m-x,c_a(x)) dx, exactly."""
    m = s + 1
    total = F(0)
    for a in range(1, s + 1):
        k = m - a
        def c(x):
            return F(s) - (a-1)*max(F(0), F(1) - k*h*x)
        cuts = {xi, F(m)}
        if k:
            t = F(1)/(k*h)
            if xi < t < m: cuts.add(t)
        # On each of the at most two subintervals, c(x) is affine;
        # intersect c(x) with m-x to collect the switching point.
        cuts = sorted(cuts)
        for u,v in zip(cuts,cuts[1:]):
            d_u = c(u) - (m-u)
            d_v = c(v) - (m-v)
            if d_u*d_v < 0:
                cut = u+(v-u)*(-d_u)/(d_v-d_u)
                cuts.append(cut)
        cuts = sorted(set(cuts))
        for u,v in zip(cuts,cuts[1:]):
            f_u = min(F(m)-u,c(u)); f_v = min(F(m)-v,c(v))
            total += (v-u)*(f_u+f_v)/2
    return total


def type_cost(p,s,xi=F(1)):
    """Hypothetical arithmetic type tau = 2(S+L)/(s+1)^2."""
    xi = F(xi)
    h = F(p+1,12) # degree of a weight-(ell+1) form on X_0(p)
    small = F(s*s)*xi
    for j in range(1,s):
        t = min(xi,F(1)/(j*h))
        small -= (s-j)*(t - j*h*t*t/2)
    large = integrate_piecewise_linear_minimum(s,h,xi)
    return F(2)*(small+large)/(s+1)**2,small,large


def totient(n):
    return sum(gcd(j,n)==1 for j in range(1,n+1))


def collision(p,Y):
    c = p; total = 0.
    while c*Y < 1:
        a = c*Y
        total += (4*pi*totient(c)/c**2)*(acos(a)-a*sqrt(1-a*a))
        c += p
    return total


def golden_max(fn, lo, hi, steps=105):
    r = (sqrt(5)-1)/2
    x=hi-r*(hi-lo); y=lo+r*(hi-lo)
    for _ in range(steps):
        if fn(x)<fn(y): lo=x; x=y; y=lo+r*(hi-lo)
        else: hi=y; y=x; x=hi-r*(hi-lo)
    z=(lo+hi)/2
    return z,fn(z)


def screen(p,s):
    tau,S,L=type_cost(p,s)
    B=12*log(p)/(p-1)
    def margin(Y):
        return s*(B-2*pi*Y) - (s+1)*float(tau) - collision(p,Y)
    # Grid first, golden refine each neighborhood: collision is continuous but
    # has finitely many layer transitions as cY crosses 1.
    lo,hi=.005,.35
    n=1400
    grid=[lo+(hi-lo)*i/n for i in range(n+1)]
    candidates=[]
    for i in range(1,n):
        if margin(grid[i])>=max(margin(grid[i-1]),margin(grid[i+1])):
            candidates.append(golden_max(margin,grid[i-1],grid[i+1]))
    Y,M=max(candidates,key=lambda ym:ym[1])
    return tau,S,L,Y,M

if __name__=='__main__':
    print('EXPLORATORY general-p hypothetical extension; NOT a validated proof.')
    print('p  s  tau_exact   tau_decimal     Y_max      margin_est')
    for p,s in [(3,5),(2,7),(2,9),(2,11),(3,7),(3,9),(5,5),(5,7),(7,3)]:
        t,S,L,Y,M=screen(p,s)
        print(f'{p:>1} {s:>2}  {str(t):>15} {float(t):>11.6f}   {Y:>8.5f}  {M:>11.5f}')
