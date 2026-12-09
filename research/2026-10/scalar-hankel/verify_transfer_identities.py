#!/usr/bin/env python3
"""Independent symbolic/exact checks of the research note.
Requires SymPy for polynomial identities and independent integer Smith form.
These checks verify identities and finite examples, not irrationality.
"""
from fractions import Fraction as F
from math import factorial, comb, gcd
from random import Random
import json
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
from scalar_smith import smith_valuations, valuation
from transvectant_packet import covariant_forms

def derivative(poly, xs):
    return sp.expand(sum(sp.diff(poly,xs[i])*xs[i+1] for i in range(len(xs)-1)))

def convolution(a,b,N):
    return [sum((a[i]*b[n-i] for i in range(n+1)),F(0)) for n in range(N+1)]

def determinant_series(M,N):
    import itertools
    out=[F(0)]*(N+1);h=len(M)
    for perm in itertools.permutations(range(h)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(h) for j in range(i+1,h))
        v=[F(1)]+[F(0)]*N
        for i,j in enumerate(perm):v=convolution(v,M[i][j],N)
        out=[a+sign*b for a,b in zip(out,v)]
    return out

def raw_J(p,s,N,eta):
    a=[F(eta)]+[F(0)]*N
    for d in range(1,N+1):
        if d%p:
            for n in range(d,N+1,d):a[n]+=F(1,d**s)
    return a

def lcm(a,b):return a*b//gcd(a,b)

def check_symbolic():
    for s in range(3,30,2):
        t=s-1;x=sp.symbols('x:'+str(s+1))
        q=sum((-1)**i*x[i]*x[t-i] for i in range(s))/2
        assert sp.expand(derivative(q,x)-x[0]*x[s])==0
    # Check the matrix differential identity in every program weight;
    # this is polynomial-time and implies the determinant derivative identity.
    for s in range(3,30,2):
        t=s-1;r=t//2;x=sp.symbols('x:'+str(s+1))
        a=[F(factorial(t-j),factorial(t))*x[j] for j in range(s)]
        M=sp.Matrix(r+1,r+1,lambda i,j:a[i+j])
        T=sp.zeros(r+1)
        for i in range(r):T[i,i+1]=r-i
        dM=M.applyfunc(lambda z:derivative(z,x))
        residual=sp.zeros(r+1);residual[r,r]=x[s]/factorial(t)
        assert (dM-T*M-M*T.T-residual).applyfunc(sp.expand)==sp.zeros(r+1)
        assert sp.trace(T)==0
    # Direct determinant derivatives at low weights, independent of matrix proof.
    for s in [3,5,7]:
        t=s-1;r=t//2;x=sp.symbols('x:'+str(s+1))
        M=sp.Matrix(r+1,r+1,lambda i,j:sp.Rational(factorial(t-i-j),factorial(t))*x[i+j])
        dh=sp.expand(M.det());small=sp.expand(M[:r,:r].det())
        assert sp.expand(derivative(dh,x)-x[s]*small/factorial(t))==0
    # Exact binomial-congruence identity, hence genuine scalarization.
    for t in [2,4,6]:
        z=sp.symbols('z:'+str(t+1));X=sp.symbols('X')
        w=[sum(comb(j,k)*X**(j-k)*z[k] for k in range(j+1)) for j in range(t+1)]
        for h in range(1,t//2+2):
            L=sp.Matrix(h,h,lambda i,k:comb(i,k)*X**(i-k) if k<=i else 0)
            A=sp.Matrix(h,h,lambda i,j:z[i+j]);B=sp.Matrix(h,h,lambda i,j:w[i+j])
            assert (B-L*A*L.T).applyfunc(sp.expand)==sp.zeros(h)
    # The squared rational-normal direction is killed by every even transvectant.
    for t in range(2,16,2):
        for k in range(2,t+1,2):
            for row in covariant_forms(t,k):
                # coefficients F_i of the pure power (U+X V)^t
                c=sum(v*comb(t,i)*comb(t,j) for (i,j),v in row.items())
                assert c==0
    return 'symbolic identities: PASS (quadratic and matrix identities s=3,...,29)'

def check_leading_constants():
    for t in range(2,30,2):
        for h in range(1,t//2+2):
            a=t-2*h+2
            M=sp.Matrix(h,h,lambda i,j:sp.Rational(factorial(t-i-j),factorial(t)))
            want=F(1,factorial(t)**h)
            for j in range(h):want*=factorial(j)*factorial(a+j)
            assert M.det()==want and want>0
    return 'factorial Hankel nonvanishing constants: PASS'

def check_denominators():
    checks=0
    for p,s,h,N in [(2,3,2,28),(3,5,2,24),(5,5,3,30),(2,7,3,20),(3,7,4,16)]:
        t=s-1
        for eta in [F(0),F(1),F(2,7)]:
            K=raw_J(p,s,N,eta)
            rows=[[F(factorial(t-j),factorial(t))*n**j*K[n] for n in range(N+1)] for j in range(2*h-1)]
            d=determinant_series([[rows[i+j] for j in range(h)] for i in range(h)],N)
            lc=[1]*(N+1)
            for n in range(1,N+1):lc[n]=lcm(lc[n-1],n)
            for n in range(N+1):
                cap=eta.denominator*factorial(t)**h
                for j in range(1,h+1):cap*=lc[n//j]**(s-2*j+2)
                assert (cap*d[n]).denominator==1
                checks+=1
    return f'fractional coefficient denominator checks: PASS ({checks} coefficients)'

def check_quadratic_denominators():
    checks=0
    for p,s in [(2,3),(3,5),(5,5),(2,7),(3,9),(5,11)]:
        N=26;t=s-1
        lc=[1]*(N+1)
        for n in range(1,N+1):lc[n]=lcm(lc[n-1],n)
        for eta in [F(0),F(1),F(2,7)]:
            K=raw_J(p,s,N,eta)
            jets=[[n**j*K[n] for n in range(N+1)] for j in range(s)]
            Q=[F(0)]*(N+1)
            for j in range(s):
                v=convolution(jets[j],jets[t-j],N)
                Q=[a+F((-1)**j,2)*b for a,b in zip(Q,v)]
            for n in range(N+1):
                cap=2*eta.denominator*lc[n]**s*lc[n//2]
                assert (cap*Q[n]).denominator==1
                checks+=1
    return f'quadratic conductor checks: PASS ({checks} coefficients)'

def check_smith():
    rng=Random(20261022);checks=0
    for ell in [2,3,5,11]:
        for n in range(1,8):
            for _ in range(6):
                precision=9
                A=[[rng.randrange(-25,26)*ell**rng.randrange(4) for j in range(n)] for i in range(n)]
                S=smith_normal_form(sp.Matrix(A),domain=ZZ)
                want=[valuation(abs(int(S[i,i])),ell,precision) for i in range(n)]
                want=[min(precision,z) for z in want]
                got=smith_valuations([[x%(ell**precision) for x in row] for row in A],ell,precision)
                assert got==want,(A,ell,want,got)
                checks+=1
    return f'independent Smith normal forms: PASS ({checks} matrices)'

if __name__=='__main__':
    for f in [check_symbolic,check_leading_constants,check_denominators,check_quadratic_denominators,check_smith]:
        print(f(),flush=True)
