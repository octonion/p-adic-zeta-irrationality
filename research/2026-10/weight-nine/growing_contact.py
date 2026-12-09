"""A growing polynomial source cancelling zeta_2(7) entrywise.
For odd n, poles -k (k=-2n,...,3n) have order six. Numerator
(2*y+n)*(y+1/2)_n**6. Two local linear jet constraints per pole.
Exact algebraic construction only: global asymptotic height bounds are not proved.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
from fractions import Fraction as F
from math import comb,lcm,gcd
import sympy as sp
import time,json,sys
from hankel_engine import partials,HS,det_rational
from research_engine import rising,logabs,oddden
from verify_hankel import no_rational_root_certificate
sys.set_int_max_str_digits(1000000)

def derivative_value(P,k,b):
    return sum((F(P[i])*comb(i,b)*(-k)**(i-b) for i in range(b,len(P))),F(0))

def determinant_polynomial(A,B):
    K=len(A)
    cur=[det_rational([[A[i][j]+x*B[i][j] for j in range(K)] for i in range(K)]) for x in range(K+1)]
    dif=[]
    while cur:
        dif.append(cur[0]);cur=[cur[i+1]-cur[i] for i in range(len(cur)-1)]
    C=[F(0)]*(K+1);P=[F(1)]
    for k,v in enumerate(dif):
        for i,c in enumerate(P):C[i]+=v*c
        Q=[F(0)]*(len(P)+1)
        for i,c in enumerate(P):Q[i]-=k*c/F(k+1);Q[i+1]+=c/F(k+1)
        P=Q
    return C


def construct(n):
    if n<=0 or n%2==0:raise ValueError('n must be positive and odd')
    d=12*n+1; rs=partials(n,a=2,r=6,pole=6); rows=[]
    for k,h in rs.items():
        h0=h[6]; assert h0
        a,b,c=h[5]/h0,h[4]/h0,h[3]/h0
        s=[F(1),a/2,b/2-a*a/8,c/2-a*b/4+a*a*a/16]
        for j in (2,3):
            row=[sum((s[j-t]*comb(i,t)*(-k)**(i-t) for t in range(min(i,j)+1)),F(0)) for i in range(d+1)]
            D=1
            for v in row:D=lcm(D,v.denominator)
            rows.append([int(D*v) for v in row])
    A=sp.Matrix(rows);ns=A.nullspace();polys=[]
    for v in ns:
        D=1
        for c in v:D=lcm(D,int(c.q))
        P=[int(D*c) for c in v];g=0
        for c in P:g=gcd(g,abs(c))
        polys.append([c//g for c in P])
    assert len(polys)>=2*n
    K=len(polys);momR=[[F(0) for j in range(K)] for i in range(K)];momZ=[[F(0) for j in range(K)] for i in range(K)]
    c1=[[F(0) for j in range(K)] for i in range(K)]
    for k,h in rs.items():
        jets=[[derivative_value(P,k,b) for b in range(6)] for P in polys]
        for i in range(K):
            for j in range(K):
                pq=[sum((jets[i][z]*jets[j][b-z] for z in range(b+1)),F(0)) for b in range(6)]
                r=[F(0)]+[sum((pq[b]*h[t+b] for b in range(7-t)),F(0)) for t in range(1,7)]
                assert r[3]==0, 'Local cancellation failed'
                c1[i][j]+=r[1]
                momZ[i][j]-=860160*r[5]
                momR[i][j]+=sum((rising(t,4)*r[t]*HS(k,t+4) for t in range(1,7)),F(0))
    assert all(c==0 for row in c1 for c in row)
    C=determinant_polynomial(momR,momZ)
    return {'n':n,'degree_budget':d,'source_dimension':K,'constraint_rank':d+1-K,
            'target_matrix_nonsingular':bool(det_rational(momZ)),
            'no_rational_root_certificate':no_rational_root_certificate(C),
            'polynomials':[[str(v) for v in P] for P in polys],
            'determinant_polynomial':[str(v) for v in C],
            'log_coefficient_l1':logabs(sum(map(abs,C),F(0))),
            'log_odd_denominator':__import__('math').log(oddden(*C))}

if __name__=='__main__':
    for n in (1,3):
        t=time.time();data=construct(n)
        json.dump(data,open(f'{WORK}/contact_n{n}.json','w'),indent=2)
        print({k:v for k,v in data.items() if k not in ('polynomials','determinant_polynomial','no_rational_root_certificate')},'no rational root mod',None if data['no_rational_root_certificate'] is None else data['no_rational_root_certificate']['prime'],'seconds',time.time()-t,flush=True)
