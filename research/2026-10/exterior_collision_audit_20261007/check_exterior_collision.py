#!/usr/bin/env python3
"""Exact checks for the sharp rational-shear exterior collision theorem.

This certifies finite algebra, not a bound on the actual zeta scalar-pivot
loss, not a density-one theorem, and not any irrationality assertion.
Python 3 standard library only. Reproduce with:
    python check_exterior_collision.py
"""
from __future__ import annotations
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path
import json


def is_prime(p: int) -> bool:
    return p >= 2 and all(p % a for a in range(2, isqrt(p) + 1))


def trim(a: list[int]) -> list[int]:
    a = a[:]
    while a and a[-1] == 0:
        a.pop()
    return a


def mul(a: list[int], b: list[int], count: int, p: int) -> list[int]:
    out = [0] * count
    for i, x in enumerate(a[:count]):
        if x:
            for j, y in enumerate(b[:count-i]):
                out[i+j] = (out[i+j] + x*y) % p
    return out


def inv(a: list[int], count: int, p: int) -> list[int]:
    if not a or not a[0] % p:
        raise ValueError('Nonunit power-series constant')
    out = [pow(a[0], -1, p)] + [0]*(count-1)
    for i in range(1, count):
        out[i] = -out[0] * sum(a[j]*out[i-j]
                  for j in range(1, min(i, len(a)-1)+1)) % p
    return out


def remainder(a: list[int], b: list[int], p: int) -> list[int]:
    a, b = trim(a), trim(b)
    if not b:
        raise ValueError('Division by zero polynomial')
    while a and len(a) >= len(b):
        scale = a[-1] * pow(b[-1], -1, p) % p
        offset = len(a) - len(b)
        for j, y in enumerate(b):
            a[offset+j] = (a[offset+j]-scale*y) % p
        a = trim(a)
    return a


def gcd_degree(a: list[int], b: list[int], p: int) -> int:
    a, b = trim(a), trim(b)
    while b:
        a, b = b, remainder(a,b,p)
    return len(a)-1


def rank_mod(matrix: list[list[int]], p: int) -> int:
    if not matrix:
        return 0
    a = [row[:] for row in matrix]
    nrows, ncols = len(a), len(a[0])
    r = 0
    for c in range(ncols):
        hit = next((i for i in range(r,nrows) if a[i][c] % p), None)
        if hit is None:
            continue
        a[r], a[hit] = a[hit], a[r]
        invpivot = pow(a[r][c],-1,p)
        a[r] = [v*invpivot % p for v in a[r]]
        for i in range(r+1,nrows):
            scale = a[i][c]
            if scale:
                a[i][c:] = [(x-scale*y) % p
                             for x,y in zip(a[i][c:],a[r][c:])]
        r += 1
        if r == nrows:
            break
    return r


def det_mod(matrix: list[list[int]], p: int) -> int:
    if any(len(row) != len(matrix) for row in matrix):
        raise ValueError('Determinant requires a square matrix')
    a = [row[:] for row in matrix]
    out = 1
    for c in range(len(a)):
        hit = next((i for i in range(c,len(a)) if a[i][c] % p),None)
        if hit is None:
            return 0
        if hit != c:
            a[c],a[hit] = a[hit],a[c]
            out = -out
        pivot = a[c][c] % p
        out = out*pivot % p
        iv = pow(pivot,-1,p)
        for i in range(c+1,len(a)):
            scale = a[i][c]*iv % p
            if scale:
                a[i][c:] = [(x-scale*y) % p
                             for x,y in zip(a[i][c:],a[c][c:])]
    return out % p


def hasse_data(ell: int) -> tuple[list[int],list[int]]:
    d = (ell-1)//2
    h = [comb(2*j,j)**2 % ell for j in range(d+1)]
    hp = [(j+1)*h[j+1] % ell for j in range(d)]
    numerator = trim(mul([0,ell-1,16 % ell],hp,d+2,ell))
    assert len(h)-1 == d
    assert len(numerator)-1 == d+1
    assert gcd_degree(numerator,h,ell) == 0
    return numerator,h


def collision_matrix(a: list[int], b: list[int], n: int, degree: int,
                     cutoff: int, ell: int) -> tuple[list[list[int]],list[int]]:
    chi = mul(a,inv(b,cutoff+1,ell),cutoff+1,ell)
    powers = [[1]+[0]*cutoff]
    for _ in range(n):
        powers.append(mul(powers[-1],chi,cutoff+1,ell))
    matrix = [[powers[j][r-k] if r >= k else 0
               for j in range(n+1) for k in range(degree+1)]
              for r in range(cutoff+1)]
    return matrix,chi


def valuation(x: Fraction, ell: int) -> int:
    if not x:
        raise ValueError('Zero valuation is infinite')
    a,b = x.numerator,x.denominator
    ans=0
    while a % ell == 0:
        a//=ell; ans+=1
    while b % ell == 0:
        b//=ell; ans-=1
    return ans


def run() -> dict:
    counts = {'hasse_coprimality':0, 'full_jet_rank':0,
              'enlarged_polynomial_tail_rank':0, 'native_vandermonde':0,
              'synthetic_symmetric_shear':0, 'integral_perturbation':0,
              'short_native_minor':0}
    rank_records=[]
    for ell in (5,7,11,13,17,19,23,29):
        a,b=hasse_data(ell)
        counts['hasse_coprimality']+=1
        d=(ell-1)//2
        for n in (1,2,3,4):
            if n+1 >= ell:
                continue
            for degree in sorted({0,1,3,d-1,d,d+1}):
                cutoff=degree+n*(d+1)
                mat,chi=collision_matrix(a,b,n,degree,cutoff,ell)
                expected=degree+1+n*min(degree+1,d+1)
                actual=rank_mod(mat,ell)
                assert actual==expected,(ell,n,degree,actual,expected)
                counts['full_jet_rank']+=1
                # Quotient out every polynomial through degree D+n, not just D.
                tail=[row[degree+1:] for row in mat[degree+n+1:]]
                tail_rank=rank_mod(tail,ell)
                assert tail_rank==n*min(degree+1,d),(ell,n,degree,tail_rank)
                counts['enlarged_polynomial_tail_rank']+=1
                if n in (2,4) and degree in (1,d-1,d):
                    rank_records.append({'ell':ell,'s':n+1,'D':degree,
                      'jet_cutoff_inclusive':cutoff,'rank':actual,
                      'collision_rank_mod_degree_D_polynomials':actual-degree-1,
                      'collision_rank_mod_degree_D_plus_s_minus_1':tail_rank})
            mat,chi=collision_matrix(a,b,n,0,n,ell)
            determinant=det_mod(mat,ell)
            assert determinant==pow((-4)%ell,n*(n+1)//2,ell)
            counts['native_vandermonde']+=1

    # These shorter cutoffs are finite tests only, NOT a claimed general bound.
    short_records=[]
    for s,degree,ell in ((3,4,101),(5,4,101),(7,4,101),(3,20,101),
                          (3,4,13),(7,4,13),(5,10,101)):
        a,b=hasse_data(ell)
        cutoff=s*(degree+1)-1
        mat,chi=collision_matrix(a,b,s-1,degree,cutoff,ell)
        determinant=det_mod(mat,ell)
        assert determinant != 0,(s,degree,ell)
        counts['short_native_minor']+=1
        short_records.append({'s':s,'D':degree,'ell':ell,
          'number_of_initial_jets':cutoff+1,'determinant_mod_ell':determinant,
          'functions':'t^a chi_ell(t)^j, ordered by j then a'})

    ell=101
    for n in (1,2,4,6):
        for degree in range(6):
            width=degree+1
            size=(n+1)*width
            for z in (1,2,3):
                diagonal=[comb(n,j)*pow(z,j,ell)%ell
                          for j in range(n+1) for _ in range(width)]
                mat=[[diagonal[i] if i==j else 0 for j in range(size)]
                     for i in range(size)]
                expected=pow(z,width*n*(n+1)//2,ell)
                for j in range(n+1):
                    expected=expected*pow(comb(n,j),width,ell)%ell
                assert det_mod(mat,ell)==expected
                counts['synthetic_symmetric_shear']+=1

    for ell in (5,13):
        for depth in (1,2,5):
            v=Fraction(1,ell**depth)
            # A0=[[1,0],[v,1]], A1=[[1,1],[v,1]].
            d1=0
            d2_a0=0
            d2_a1=valuation(1-v,ell)
            assert d2_a1 == -depth
            assert max(0,-d1)+max(0,d1-d2_a0)==0
            assert max(0,-d1)+max(0,d1-d2_a1)==depth
            counts['integral_perturbation']+=1

    return {'status':'Passed exact finite checks. No zeta irrationality or '
                     'scalar-profile asymptotic is certified.',
            'counts':counts,'total_checks':sum(counts.values()),
            'rank_records':rank_records,'short_native_minors':short_records,
            'scope':'The full-jet theorem uses cutoff N >= D+n*delta. '
                    'Shorter natural cutoffs listed here are individual tests only.'}


if __name__=='__main__':
    result=run()
    path=Path(__file__).with_name('results.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'counts':result['counts'], 'total':result['total_checks'],
                      'short_native_minors':result['short_native_minors']},indent=2))
