#!/usr/bin/env python3
"""Exhaustive finite certificate for universal eta-affine polynomials (s=5).

R(w + eta*(1,x,x^2,x^3,x^4)) has degree <=1 in eta for ALL w,x iff
sum_{i+j=k} partial_i partial_j R = 0 for k=0,...,8.
The exact integer linear systems in degrees 2,3,4 have nullities 6,1,0.
Full rank modulo 101 plus explicit rational kernel vectors certifies this.
No claim of Q(f)-independence of the evaluated modular germs is made.
"""
from itertools import product
from math import comb
import json
import sympy as sp

def compositions(d,n):
    if n==1:
        yield (d,);return
    for a in range(d+1):
        for b in compositions(d-a,n-1):yield (a,)+b

def constraints(n,d):
    cols=list(compositions(d,n));small=list(compositions(d-2,n))
    rows=[(k,a) for k in range(2*n-1) for a in small];index={r:i for i,r in enumerate(rows)}
    A=[[0]*len(cols) for _ in rows]
    for c,alpha in enumerate(cols):
        for i in range(n):
            if not alpha[i]:continue
            for j in range(n):
                beta=list(alpha);beta[i]-=1
                if not beta[j]:continue
                coeff=alpha[i]*beta[j];beta[j]-=1
                A[index[i+j,tuple(beta)]][c]+=coeff
    return A,cols

def mod_rank(A,p):
    A=[[x%p for x in row] for row in A];r=0;h=len(A);w=len(A[0])
    for col in range(w):
        pivot=next((i for i in range(r,h) if A[i][col]),None)
        if pivot is None:continue
        A[r],A[pivot]=A[pivot],A[r];a=pow(A[r][col],-1,p)
        A[r]=[(x*a)%p for x in A[r]]
        for i in range(r+1,h):
            c=A[i][col]
            if c:A[i]=[(u-c*v)%p for u,v in zip(A[i],A[r])]
        r+=1
        if r==h:break
    return r

def run():
    w=sp.symbols('w:5');x=sp.symbols('x');v=[x**i for i in range(5)]
    H=sp.Matrix(3,3,lambda i,j:w[i+j]).det().expand()
    delta=lambda f:sp.expand(sum(v[i]*sp.diff(f,w[i]) for i in range(5)))
    assert delta(delta(H))==0 and H!=0
    reports=[]
    for d,expected in [(2,6),(3,1),(4,0)]:
        A,cols=constraints(5,d);rank=mod_rank(A,101)
        # An independent exact rational nullspace calculation checks both bounds.
        ns=sp.Matrix(A).nullspace()
        assert len(cols)-rank==len(ns)==expected
        reports.append(dict(degree=d,rows=len(A),columns=len(cols),rank_mod_101=rank,
                            rational_nullity=len(ns)))
    print(json.dumps(dict(status='PASS',homogeneous_dimensions=[1,5,6,1],
       total_dimension=13,degree_ge_4_dimension=0,certificate=reports),indent=2))

if __name__=='__main__':run()
