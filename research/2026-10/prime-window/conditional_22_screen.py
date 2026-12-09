#!/usr/bin/env python3
"""Re-evaluate all 22 values with the *conditional* generalized scalar
higher-Hasse-contact source and full-minor length bounds (the Oct 7 p=3,s=5
mechanism).  Exact Fraction integrals for the arithmetic type; ordinary
floating-point optimization of the real energy. No new theorem is asserted.
"""
from fractions import Fraction as F
from math import gcd,log,pi,acos,sqrt
from scipy.optimize import minimize_scalar

def lin_min_integral(u,v,f,g):
    # affine functions f, g on [u,v]; insert crossing if any.
    a,b=f(u)-g(u),f(v)-g(v)
    cuts=[u,v]
    if a*b<0:
        z=u+(v-u)*(-a)/(b-a)
        cuts=[u,z,v]
    return sum((w-z)*(min(f(z),g(z))+min(f(w),g(w)))/2
               for z,w in zip(cuts,cuts[1:]))

def integral_pos_linear(b, H):
    t=min(b,1/H)
    return t-H*t*t/2

def arithmetic(p,s):
    h=F(p+1,12);m=s+1
    S=F(s*s)
    for j in range(1,s):
        S-=(s-j)*integral_pos_linear(F(1),j*h)
    L=F(0)
    for a in range(1,s+1):
        k=(m-a)*h
        def c(x):return F(s)-(a-1)*max(F(0),F(1)-k*x)
        def cap(x):return F(m)-x
        cuts=[F(1),F(m)]
        if k:
            z=F(1)/k
            if 1<z<m:cuts.insert(1,z)
        for u,v in zip(cuts,cuts[1:]):
            L+=lin_min_integral(u,v,c,cap)
    return 2*(S+L)/m**2,S,L

def phi(n):return sum(gcd(i,n)==1 for i in range(1,n+1))

def collision(p,Y):
    total=0.0
    for c in range(p,int(1/Y)+p,p):
        t=c*Y
        if t>=1:break
        total+=4*pi*phi(c)/(c*c)*(acos(t)-t*sqrt(1-t*t))
    return total

def margin(p,s,Y,tau):
    B=12*log(p)/(p-1)
    return s*(B-2*pi*Y)-(s+1)*float(tau)-collision(p,Y)

def best(p,s):
    tau,S,L=arithmetic(p,s)
    # Compare all promising local maxima on a fine grid, separately optimize.
    lo,hi=.015,min(.35,1/p-.0001)
    n=400; xs=[lo+(hi-lo)*i/n for i in range(n+1)]
    vs=[margin(p,s,x,tau) for x in xs]
    best=(vs[0],xs[0])
    for i in range(1,n):
        if vs[i]>=max(vs[i-1],vs[i+1]):
            res=minimize_scalar(lambda y:-margin(p,s,y,tau),bounds=(xs[i-1],xs[i+1]),method='bounded',options={'xatol':1e-12})
            if -res.fun>best[0]:best=(-res.fun,res.x)
    if vs[-1]>best[0]:best=(vs[-1],xs[-1])
    return tau,best[0],best[1], S,L

if __name__=='__main__':
    print('CONDITIONAL scalar Hasse-contact model, NOT 22 irrationality proofs')
    print(' p  s        tau(exact)       margin*    Y*     saving_type_required')
    for p,s in [(2,s) for s in range(3,30,2)]+[(3,s) for s in range(3,12,2)]+[(5,3),(5,5),(7,3)]:
        t,M,Y,S,L=best(p,s)
        print(f'{p:>2} {s:>2} {str(t):>20} {M:>11.4f} {Y:>7.4f} {max(0,-M/(s+1)):>12.4f}')
