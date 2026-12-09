#!/usr/bin/env python3
"""Exact checks for the Legendre-frame obstruction.

These checks concern actual formal frame formulae, not a proof of any zeta
irrationality, scalar-pivot window, or D^2 asymptotic. Python standard library.
"""
from __future__ import annotations
from fractions import Fraction
from math import comb, factorial
import json
from pathlib import Path


def prime(n: int) -> bool:
    return n >= 2 and all(n % a for a in range(2, int(n**0.5)+1))


def mul(a: list[int], b: list[int], n: int, p: int) -> list[int]:
    c = [0]*n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n-i]):
                c[i+j] = (c[i+j]+x*y) % p
    return c


def power(a: list[int], k: int, n: int, p: int) -> list[int]:
    if k < 0:
        a, k = inv(a, n, p), -k
    r = [1]+[0]*(n-1)
    while k:
        if k & 1:
            r = mul(r, a, n, p)
        a = mul(a, a, n, p)
        k >>= 1
    return r


def inv(a: list[int], n: int, p: int) -> list[int]:
    if not a[0] % p:
        raise ValueError('Power-series inverse requires unit constant')
    c = [pow(a[0], -1, p)]+[0]*(n-1)
    for k in range(1,n):
        c[k] = (-c[0]*sum(a[j]*c[k-j] for j in range(1,min(k,len(a)-1)+1))) % p
    return c


def trim(a: list[int]) -> list[int]:
    a=a[:]
    while a and a[-1] == 0:
        a.pop()
    return a


def rem(a: list[int], b: list[int], p: int) -> list[int]:
    a,b=trim(a),trim(b)
    while len(a)>=len(b) and a:
        q=a[-1]*pow(b[-1],-1,p)%p
        off=len(a)-len(b)
        for i,x in enumerate(b):
            a[off+i]=(a[off+i]-q*x)%p
        a=trim(a)
    return a


def gcd_degree(a: list[int], b: list[int], p: int) -> int:
    while trim(b):
        a,b=b,rem(a,b,p)
    return len(trim(a))-1


def poly_eval(a: list[int], x: int, p: int) -> int:
    y=0
    for c in reversed(a):
        y=(y*x+c)%p
    return y


def convolution(a: list[Fraction], b: list[Fraction], n: int) -> list[Fraction]:
    c=[Fraction(0)]*n
    for i,x in enumerate(a[:n]):
        if x:
            for j,y in enumerate(b[:n-i]):
                if y:
                    c[i+j]+=x*y
    return c


def valuation(x: Fraction, ell: int) -> int | None:
    if not x:
        return None
    num,den=x.numerator,x.denominator
    v=0
    while num%ell == 0:
        num//=ell;v+=1
    while den%ell == 0:
        den//=ell;v-=1
    return v


def raw_J(s: int, n: int) -> list[Fraction]:
    # Width-two q: J_s(q^2); level p=2 excludes even divisors.
    a=[Fraction(0)]*n
    for d in range(1,(n-1)//2+1,2):
        value=Fraction(1,d**s)
        for r in range(d,(n-1)//2+1,d):
            a[2*r]+=value
    return a


def run() -> dict:
    counts={'hasse_lucas':0,'hasse_simple_roots':0,'frame_characters':0,
            'actual_top_coordinate_pole':0}
    details=[]
    for ell in [p for p in range(5,102) if prime(p)]:
        n=2*ell+3
        h=[comb(2*j,j)**2%ell for j in range(n)]
        d=(ell-1)//2
        H=h[:d+1]
        hp=[(j+1)*h[j+1]%ell for j in range(n-1)]+[0]
        Hp=[(j+1)*H[j+1]%ell for j in range(d)]
        frozen=[0]*n
        for j in range((n-1)//ell+1):
            frozen[j*ell]=h[j]
        assert mul(H,frozen,n,ell)==h
        assert mul(H,power(h,ell-1,n,ell),n,ell)==[1]+[0]*(n-1)
        counts['hasse_lucas']+=1
        assert H[0] == 1
        assert poly_eval(H,pow(16,-1,ell),ell)==pow(-1,d,ell)
        assert gcd_degree(H,Hp,ell)==0
        counts['hasse_simple_roots']+=1

    # Verify each raw-depth multiplier in the archived BGG expansion.
    for ell in (19,23,29,31,37):
        n=ell+7
        h=[comb(2*j,j)**2%ell for j in range(n+1)]
        hp=[(j+1)*h[j+1]%ell for j in range(n)]
        h=h[:n]
        H=h[:(ell-1)//2+1]
        Hp=[(j+1)*H[j+1]%ell for j in range(len(H)-1)]
        a=[0,1,(-16)%ell]+[0]*(n-3)
        L=mul(Hp,inv(H,n,ell),n,ell)
        x=mul(a,L,n,ell)
        theta_h=mul(mul(a,power(h,2,n,ell),n,ell),hp,n,ell)
        for s in (3,5,7):
            ns=s-1
            for e in range(1,s+1):
                j=e-1
                for i in range(j+1):
                    # Constants agree on the two sides and are ell-units.
                    c=(-1)**i*factorial(ns)//factorial(ns-j)*comb(j,i)
                    assert c%ell
                    left=mul(power(h,3*i-j-ns,n,ell),power(theta_h,j-i,n,ell),n,ell)
                    right=mul(power(h,2*e-s-1,n,ell),power(x,j-i,n,ell),n,ell)
                    assert left==right
                    counts['frame_characters']+=1

    # Native top-coordinate example: ell^2 h(q)^4 K_5 - h(q)^2 K_3.
    for ell in (7,11,13,17,19,23,29):
        n=2*ell+2
        theta=[Fraction(0)]*n
        theta[0]=1
        for j in range(1,int((n-1)**.5)+1):
            theta[j*j]=2
        h=convolution(theta,theta,n)
        h2=convolution(h,h,n)
        h4=convolution(h2,h2,n)
        for eta3,eta5 in ((Fraction(0),Fraction(0)),(Fraction(1,2),Fraction(2,3)),(Fraction(3),Fraction(-2))):
            K3,K5=raw_J(3,n),raw_J(5,n)
            K3[0],K5[0]=eta3,eta5
            x=convolution(h4,K5,n)
            y=convolution(h2,K3,n)
            F=[ell**2*xj-yj for xj,yj in zip(x,y)]
            bad=[j for j,c in enumerate(F) if c and valuation(c,ell)<0]
            assert bad and bad[0]==2*ell+1
            assert valuation(F[2*ell+1],ell)==-3
            unit=F[2*ell+1]*ell**3
            assert unit.denominator%ell
            residue=unit.numerator*pow(unit.denominator,-1,ell)%ell
            assert residue==8%ell
            counts['actual_top_coordinate_pole']+=1
        details.append({'ell':ell,'first_nonintegral_degree':2*ell+1,
                        'valuation':-3,'scaled_leading_residue':8%ell})
    return {'status':'Exact finite checks passed; no irrationality or scalar-profile conclusion.',
            'counts':counts,'total':sum(counts.values()),'top_coordinate_examples':details}

if __name__=='__main__':
    result=run()
    text=json.dumps(result,indent=2)
    Path(__file__).with_name('results.json').write_text(text+'\n')
    print(text)
