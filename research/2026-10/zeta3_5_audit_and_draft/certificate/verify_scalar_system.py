#!/usr/bin/env python3
"""Exact symbolic check of the five native differential equations.

This is polynomial algebra in independent formal symbols H,x,C,K_0,...,K_5
with delta H=-2Hx, delta x=x^2-C, delta K_j=H^{-1}K_{j+1}.
No numerical specialization is used for this symbolic check.
Additional q-series checks of the modular rational functions are finite.
"""
from math import comb, factorial
from fractions import Fraction
import json
from pathlib import Path
from native_contact_check import series,mul,power,theta

def clean(d):return {k:v for k,v in d.items() if v}
def add(a,b,factor=1):
    d=a.copy()
    for k,v in b.items():d[k]=d.get(k,0)+factor*v
    return clean(d)
def cmul(a):return {(h,x,c+1,j):v for (h,x,c,j),v in a.items()}
def deriv(a):
    d={}
    def term(key,value):d[key]=d.get(key,0)+value
    for (h,x,c,j),v in a.items():
        assert c==0
        term((h,x+1,c,j),v*(-2*h+x))
        if x:term((h,x-1,c+1,j),-v*x)
        term((h-1,x,c,j+1),v)
    return clean(d)
def Fi(i):
    return {(j-2,j-i,0,4-j):(-1)**j*factorial(4)//factorial(4-j)*comb(j,i)
            for j in range(i,5)}

def main():
    fs=[Fi(i) for i in range(5)]
    assert deriv(fs[0])==add({(-3,0,0,5):1},cmul(fs[1]),-1)
    for i in range(1,4):
        rhs=add({k:-(5-i)*v for k,v in fs[i-1].items()},cmul(fs[i+1]),-(i+1))
        assert deriv(fs[i])==rhs
    assert deriv(fs[4])=={k:-v for k,v in fs[3].items()}
    for k in range(5):
        for i in range(5-k):
            assert factorial(4-k)*comb(4,i)*comb(4-i,k)==factorial(4)//factorial(k)*comb(4-k,i)
    assert (Fraction(1,27)-27)/504==Fraction(-13,243)
    N=80;M=1000000007
    f,H,x=series(N,M)
    one=[1]+[0]*(N-1)
    z=[(a+27*b)%M for a,b in zip(one,f)]
    C=[6*v%M for v in mul(f,power(z,-2,M),M)]
    nativeC=[(pow(2,-1,M)*a-3*pow(4,-1,M)*b)%M for a,b in zip(
       mul(theta(theta(H,M),M),power(H,-3,M),M),
       mul(power(theta(H,M),2,M),power(H,-4,M),M))]
    assert C==nativeC
    sig=[0]*N
    Eevil=[0]*N
    for d in range(1,N):
        for n in range(d,N,d):sig[n]+=d
        if d%3:
            for n in range(d,N,d):Eevil[n]+=pow(n//d,5)
    V=mul(Eevil,power(H,-3,M),M)
    rationalV=mul(mul(f,[(a+39*b)%M for a,b in zip(one,f)],M),power(z,-2,M),M)
    assert V==rationalV
    E2=[1]+[-24*sig[n]%M for n in range(1,N)]
    rationalx=[(-a+b)*pow(12,-1,M)%M for a,b in zip(
        mul(E2,power(H,-1,M),M),
        mul([(a-81*b)%M for a,b in zip(one,f)],power(z,-1,M),M))]
    assert x==rationalx
    result={'symbolic_differential_equations':5,'symbolic_contraction_coefficients':15,
       'fricke_constant':'-13/243','modular_series_checks':3,
       'series_terms':N,'series_modulus':M,'passed':True,
       'scope':'Symbolic system identities are exact. Finite q-series checks supplement the valence proofs.'}
    Path(__file__).with_name('scalar_system_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
