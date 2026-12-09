"""Exact polynomial-contact isolation of zeta_2(9) from third derivatives.
The lemma is proved in the accompanying note. Sympy verifies finite examples only.
"""
import sympy as s
from fractions import Fraction as F
from hankel_engine import HS
from research_engine import rising
x,u,X=s.symbols('x u X')

def local_jets(W,a,order=6):
    V=s.cancel(W*(x-a)**order)
    return [s.diff(V,x,k).subs(x,a)/s.factorial(k) for k in range(order)]

def contact_space(W,nodes,degree):
    rows=[]
    for a in nodes:
        H=local_jets(W,a)
        if not H[0]: raise ValueError('Poles must have exact order six')
        ratios=[s.cancel(h/H[0]) for h in H]
        # square root of 1+z1*u+z2*u^2+z3*u^3; no algebraic coefficients required
        z1,z2,z3=ratios[1:4]
        sq=1+z1*u/2+(z2/2-z1*z1/8)*u*u+(z3/2-z1*z2/4+z1**3/16)*u**3
        for j in (2,3):
            rows.append([s.expand((a+u)**i*sq).coeff(u,j) for i in range(degree+1)])
    A=s.Matrix(rows)
    polys=[]
    for v in A.nullspace():
        den=s.ilcm(*[c.q for c in v]); v=v*den
        g=s.igcd(*[int(c) for c in v]);v=v/g
        polys.append(s.factor(sum(v[i]*x**i for i in range(degree+1))))
    return A,polys

def coefficient(Fun,nodes,i):
    return s.cancel(sum(local_jets(Fun,a)[6-i] for a in nodes))

def functional_matrix(W,nodes,P):
    mat=[]
    for p in P:
        row=[]
        for q in P:
            Wpq=s.cancel(p*q*W)
            assert coefficient(Wpq,nodes,1)==0
            assert coefficient(Wpq,nodes,3)==0
            c5=coefficient(Wpq,nodes,5)
            rho=F(0)
            for a in nodes:
                H=local_jets(Wpq,a)
                for i in range(1,7):
                    rho+=rising(i,4)*F(H[6-i])*HS(-a,i+4)
            row.append(s.Rational(rho.numerator,rho.denominator)-860160*c5*X)
        mat.append(row)
    return s.Matrix(mat)

if __name__=='__main__':
    W=1/(x**6*(x+1)**6);nodes=[0,-1]
    A,P=contact_space(W,nodes,5)
    print('Constraint rank',A.rank(),'kernel dimension',len(P))
    print('Integral polynomial basis:',P)
    C=s.Matrix([[coefficient(s.cancel(p*q*W),nodes,5) for q in P] for p in P])
    print('Target residue matrix',C,'det',C.det())
    M=functional_matrix(W,nodes,P)
    print('Pure zeta_2(9) moment matrix:',M)
    det=s.factor(M.det());print('Determinant polynomial:',det)
    print('Discriminant:',s.discriminant(det,X))
    assert C.det()!=0
    assert s.degree(det,X)==len(P)
    print('CONTACT/PURITY/NONZERO-POLYNOMIAL CHECKS: PASS')
