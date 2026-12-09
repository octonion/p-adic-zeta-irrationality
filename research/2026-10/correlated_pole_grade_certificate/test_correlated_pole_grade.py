#!/usr/bin/env python3
"""Exact finite algebra tests; these do not validate any modular hypotheses."""
from fractions import Fraction as F
from math import comb, factorial
import sympy as sp

q, X = sp.symbols('q X')

def val(z, ell):
    z=F(z)
    if not z: return 10**9
    def v(n):
        n=abs(n); out=0
        while n%ell==0:
            n//=ell; out+=1
        return out
    return v(z.numerator)-v(z.denominator)

def raw(s,e,N,p=2):
    out=[F(0)]*(N+1)
    for n in range(1,N+1):
        out[n]=F(sum((n//d)**s for d in range(1,n+1)
                     if n%d==0 and d%p!=0), n**e)
    return out

def multiply(poly, series,N):
    out=[F(0)]*(N+1)
    for (deg,), coeff in sp.Poly(sp.expand(poly),q).terms():
        coeff=F(int(coeff))
        for k in range(N-deg+1): out[k+deg]+=coeff*series[k]
    return out

def evaluate(P,s,ell,N,eta=1):
    n=s-1; out=[F(0)]*(N+1)
    for k in range(s):
        multiplier=sp.expand(sp.diff(P,X,k)/factorial(k)).subs(X,q+ell*q*q)
        multiplier=sp.expand((-1)**(n-k)*factorial(n-k)*multiplier)
        series=raw(s,s-k,N)
        if k==0: series[0]=F(eta)
        vals=multiply(multiplier,series,N)
        out=[a+b for a,b in zip(out,vals)]
    return out

def pivot_profile(rows,ell):
    A=[row[:] for row in rows]; rank=0; values=[]
    if not A:return values
    R,C=len(A),len(A[0])
    for i in range(R):
        nonzero=[j for j in range(rank,C) if A[i][j]]
        if not nonzero:continue
        j=min(nonzero,key=lambda z:val(A[i][z],ell))
        for row in A:row[rank],row[j]=row[j],row[rank]
        pivot=A[i][rank]; values.append(val(pivot,ell))
        for j in range(rank+1,C):
            c=A[i][j]/pivot
            assert val(c,ell)>=0
            if c:
                for k in range(R):A[k][j]-=c*A[k][rank]
        rank+=1
        if rank==C:break
    return values

def main():
    checks=0
    for s,ell,D,N in [(3,5,3,17),(5,7,3,19)]:
        for j in range(1,min(s,D+1)):
            for d in range(D-j+1):
                for u in range(s-j):
                    P=sp.expand((X-q)**j*q**d*X**u)
                    for k in range(s):
                        deriv=sp.expand((sp.diff(P,X,k)/factorial(k)).subs(X,q+ell*q*q))
                        for coeff in sp.Poly(deriv,q).all_coeffs():
                            assert val(int(coeff),ell)>=max(j-k,0)
                    E=evaluate(P,s,ell,N)
                    assert min(val(c,ell) for c in E)>=-(s-j)
                    assert all(val(c,ell)>=0 for c in E[:ell])
                    checks+=1
    s,ell,D,N=3,5,2,17
    columns=[]
    for d in range(D+1):
        col=[F(0)]*(N+1);col[d]=F(1);columns.append(col)
    for d in range(D+1):
        for u in range(s):columns.append(evaluate(q**d*X**u,s,ell,N))
    rows=[list(r) for r in zip(*columns)]
    values=pivot_profile(rows,ell)
    loss=sum(max(0,-a) for a in values)
    r=s*(D+1)
    ranks={j:(s-j)*max(0,D-j+1) for j in range(1,s)}
    ranks[s]=0
    bound=sum(min(N+1-ell,r-ranks[s-a+1]) for a in range(1,s+1))
    assert loss<=bound
    print({'contact_polynomials_tested':checks,
           'toy_model':{'s':s,'ell':ell,'D':D,'N':N},
           'source_columns':len(columns),'detected_rank':len(values),
           'primitive_pivot_valuations':values,
           'actual_scalar_loss':loss,'contact_upper_bound':bound,
           'old_tail_upper_bound':s*min(N+1-ell,r),
           'scope':'Exact toy algebra; not the modular source.'})
if __name__=='__main__':main()
