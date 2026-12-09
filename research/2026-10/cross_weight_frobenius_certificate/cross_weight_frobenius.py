#!/usr/bin/env python3
"""Exact finite checks for the cross-weight Frobenius jet theorem.

These tests supplement the proofs. They do not verify the modular source
alignment required to apply the theorem to p-adic zeta irrationality.
Only Python's standard library is used.
"""
from fractions import Fraction as F
import json
from pathlib import Path


def vp(x, p):
    x = F(x)
    if not x:
        return None
    a, b = abs(x.numerator), x.denominator
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def integral(x, p):
    v = vp(x, p)
    return v is None or v >= 0


def raw_coeff(p, s, e, n):
    if n == 0:
        return F(0)
    return sum((F(n // d) ** s for d in range(1, n + 1)
                if n % d == 0 and d % p != 0), F(0)) / F(n) ** e


def newton_coeff(j):
    c = [1]
    for u in range(1, j + 1):
        out = [0] * (len(c) + 1)
        for i, a in enumerate(c):
            out[i] -= u * u * a
            out[i + 1] += a
        c = out
    return c


def linear_raw(p, s0, e, j, N):
    c = newton_coeff(j)
    return [sum((F(a) * raw_coeff(p, s0 + 2*i, e, n)
                 for i, a in enumerate(c)), F(0)) for n in range(N + 1)]


def det(a):
    a = [[F(x) for x in r] for r in a]
    n = len(a)
    out = F(1)
    for j in range(n):
        k = next((i for i in range(j, n) if a[i][j]), None)
        if k is None:
            return F(0)
        if k != j:
            a[j], a[k] = a[k], a[j]
            out = -out
        pivot = a[j][j]
        out *= pivot
        for i in range(j+1, n):
            c = a[i][j] / pivot
            for t in range(j+1, n):
                a[i][t] -= c*a[j][t]
    return out


def mul(a, b, N):
    out = [F(0)] * (N+1)
    for i, x in enumerate(a[:N+1]):
        if x:
            for j, y in enumerate(b[:N+1-i]):
                if y:
                    out[i+j] += x*y
    return out


def compose(a, q, N):
    power = [F(1)] + [F(0)]*N
    out = [F(0)]*(N+1)
    for c in a[:N+1]:
        if c:
            out = [x+c*y for x,y in zip(out, power)]
        power = mul(power, q, N)
    return out


def modp(x, p):
    x = F(x)
    assert x.denominator % p
    return (x.numerator % p) * pow(x.denominator % p, -1, p) % p


def rank_mod(a, p):
    if not a or not a[0]:
        return 0
    a = [[modp(x, p) for x in row] for row in a]
    r = 0
    for j in range(len(a[0])):
        k = next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:
            continue
        a[r],a[k]=a[k],a[r]
        z=pow(a[r][j],-1,p)
        a[r]=[(x*z)%p for x in a[r]]
        for i in range(r+1,len(a)):
            z=a[i][j]
            if z:
                a[i]=[(x-z*y)%p for x,y in zip(a[i],a[r])]
        r += 1
        if r == len(a):
            break
    return r


def scalar_pivot_losses(a, p):
    """Use Z_p-unimodular column steps to follow saturated scalar pivots."""
    a = [[F(x) for x in row] for row in a]
    cols = len(a[0]) if a else 0
    pivot_vals = []
    for n in range(len(a)):
        if not cols:
            break
        candidates = [(vp(a[n][j],p),j) for j in range(cols) if a[n][j]]
        if not candidates:
            continue
        value,j = min(candidates)
        pivot_vals.append(value)
        # Kernel generators b_i - (c_i/c_j)b_j have p-integral coefficients.
        others=[i for i in range(cols) if i != j]
        ratios=[a[n][i]/a[n][j] for i in others]
        assert all(integral(t,p) for t in ratios)
        a=[[row[i]-ratio*row[j] for i,ratio in zip(others,ratios)] for row in a]
        cols -= 1
    return sum(max(0,-x) for x in pivot_vals), pivot_vals


def run():
    counts = {"raw_coefficient_checks":0,"exact_determinants":0,
              "frobenius_coefficient_checks":0,"newton_integral_coefficients":0,
              "first_poles":0,"scalar_matrix_cases":0,"twist_obstructions":0}
    scalar_cases=[]
    for p in (2,3,5,7):
        for s0 in (3,5):
            for e in range(1,min(s0,3)+1):
                for k in (1,2,3,4):
                    M=[[raw_coeff(p,s0+2*j,e,r) for j in range(k)]
                       for r in range(1,k+1)]
                    expected=F(1)
                    for r in range(1,k+1):
                        expected *= F(r)**(s0-e)
                        for u in range(1,r):
                            expected *= r*r-u*u
                    assert det(M)==expected
                    counts["exact_determinants"]+=1
                    j=k-1
                    coeff=linear_raw(p,s0,e,j,j+1)
                    assert all(not x for x in coeff[:j+1])
                    diagonal=F(j+1)**(s0-e)
                    for u in range(1,j+1):
                        diagonal *= (j+1)**2-u*u
                    assert coeff[j+1]==diagonal
                    counts["raw_coefficient_checks"]+=j+2
    for p in (2,3,5):
        for ell in (7,11,13):
            if p==ell:
                continue
            for s0 in (3,5):
                for e in (1,2,3):
                    for j in range(4):
                        if ell<=2*j+1:
                            continue
                        N=(j+1)*ell
                        coeff=linear_raw(p,s0,e,j,N)
                        for n in range(N+1):
                            frob=coeff[n//ell]/ell**e if n%ell==0 else F(0)
                            assert integral(coeff[n]-frob,ell)
                            counts["frobenius_coefficient_checks"]+=1
                        assert all(integral(x,ell) for x in coeff[:N])
                        counts["newton_integral_coefficients"]+=N
                        assert vp(coeff[N],ell)==-e
                        counts["first_poles"]+=1
    # Nontrivial integral reparametrization q=z+z^2, and shared h_t=z^t(1+2z).
    for p,ell,s0,e,k,D,N in ((2,11,3,2,3,2,29),
                            (3,13,3,3,4,3,43),
                            (5,11,5,1,3,1,25),
                            (2,11,3,1,3,2,12)):
        q=[F(0),F(1),F(1)]+[F(0)]*(N-2)
        series=[compose([raw_coeff(p,s0+2*j,e,n) for n in range(N+1)],q,N)
                for j in range(k)]
        columns=[]
        for j in range(k):
            for t in range(D+1):
                h=[F(0)]*(N+1)
                h[t]=1
                if t+1<=N:
                    h[t+1]=2
                columns.append(mul(h,series[j],N))
        matrix=[list(row) for row in zip(*columns)]
        scaled=[[x*ell**e for x in row] for row in matrix]
        assert all(integral(x,ell) for row in scaled for x in row)
        W=sum(min(D+1,max(0,N-j*ell+1)) for j in range(1,k+1))
        assert rank_mod(scaled,ell)==W
        # Validate explicit triangular active Newton columns, all at full depth e.
        pivot_list=[]
        newcols=[]
        for j in range(k):
            c=newton_coeff(j)
            B=[sum((F(c[i])*series[i][n] for i in range(j+1)),F(0))
               for n in range(N+1)]
            for t in range(D+1):
                h=[F(0)]*(N+1);h[t]=1
                if t+1<=N:h[t+1]=2
                col=mul(h,B,N)
                onset=(j+1)*ell+t
                if onset<=N:
                    assert all(integral(x,ell) for x in col[:onset])
                    assert vp(col[onset],ell)==-e
                    pivot_list.append(onset)
                    newcols.append(col)
                else:
                    assert all(integral(x,ell) for x in col)
        assert len(newcols)==W and len(set(pivot_list))==W
        unitminor=[[ell**e*col[n] for col in newcols] for n in pivot_list]
        assert integral(det(unitminor),ell) and vp(det(unitminor),ell)==0
        loss,pivots=scalar_pivot_losses(matrix,ell)
        assert loss<=e*W
        scalar_cases.append({"p":p,"ell":ell,"s0":s0,"e":e,"k":k,"D":D,"N":N,
                             "W":W,"denominator_module_length":e*W,
                             "actual_truncated_scalar_loss":loss,"pivot_valuations":pivots})
        counts["scalar_matrix_cases"]+=1
    # Unequal fixed integral unit multipliers U^i destroy the ell-scale delay.
    for p in (2,3,5):
        for ell in (11,13):
            for e in (1,2,3):
                for j in (1,2,3):
                    N=ell+1;c=newton_coeff(j)
                    U=[F(1),F(1)]+[F(0)]*(N-1)
                    power=[F(1)]+[F(0)]*N
                    twisted=[F(0)]*(N+1)
                    for i in range(j+1):
                        R=[raw_coeff(p,3+2*i,e,n) for n in range(N+1)]
                        term=mul(power,R,N)
                        twisted=[a+c[i]*b for a,b in zip(twisted,term)]
                        power=mul(power,U,N)
                    assert all(integral(x,ell) for x in twisted[:ell+1])
                    assert vp(twisted[ell+1],ell)==-e
                    counts["twist_obstructions"]+=1
    return {"status":"all exact assertions passed", "counts":counts,
            "scope":"Raw cross-weight theorem and common-multiplier scalar model only; no modular alignment or irrationality claim.",
            "scalar_cases":scalar_cases}

if __name__ == "__main__":
    result=run()
    path=Path(__file__).with_name("cross_weight_frobenius_tests.json")
    path.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
