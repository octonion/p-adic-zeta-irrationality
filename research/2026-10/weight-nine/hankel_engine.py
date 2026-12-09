"""Exact scalar Hankel-polynomial experiments for individual 2-adic zeta values.
No asymptotic irrationality conclusion is built into this program.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
from fractions import Fraction as F
from math import prod, factorial, comb, lcm, log
from research_engine import logabs, oddden, rising, vp
import time,json


def partials(n,a=1,r=8,pole=4):
    nodes=list(range(-a*n,(a+1)*n+1)); out={}
    for k in nodes:
        center=2*k==n
        C=F(prod((2*(h-k)+1)**r for h in range(n)), 2**(r*n)*prod((t-k)**pole for t in nodes if t!=k))
        C*=2 if center else n-2*k
        M=pole-1-int(center)
        sig=[F(0)]
        for j in range(1,M+1):
            s=sum((r*F(2,2*(h-k)+1)**j for h in range(n)),F(0))
            s-=sum((pole*F(1,t-k)**j for t in nodes if t!=k),F(0))
            if not center:s+=F(2,n-2*k)**j
            sig.append(s)
        u=[F(1)]
        for j in range(1,M+1):
            u.append(sum(((-1)**(b-1)*sig[b]*u[j-b] for b in range(1,j+1)),F(0))/j)
        out[k]=[F(0)]*(pole+1)
        for i in range(1,pole+1):
            d=pole-i-int(center)
            if 0<=d<len(u):out[k][i]=C*u[d]
    return out


def HS(k,s):
    if k>=0:return sum((F(2,2*h+1)**s for h in range(k)),F(0))
    return -sum((F(2,2*h+1)**s for h in range(k,0)),F(0))


def moment_data(n,K,a=1,r=8,j=5,pole=4):
    if pole != 4 or j < 1 or j % 2 == 0:
        raise ValueError('This purity routine requires pole order four and positive odd j')
    degW=1+r*n-pole*((2*a+1)*n+1)
    if 2*K-2+degW>-2:raise ValueError('Not enough degree room for purity')
    rs=partials(n,a,r,pole)
    alpha={};beta={}
    for k,H in rs.items():
        alpha[k]=[-rising(3,j+1)*2**(j+4)*H[3+b] if 3+b<=pole else F(0) for b in range(pole)]
        beta[k]=[sum((rising(i,j+1)*H[i+b]*HS(k,i+j+1) for i in range(1,pole-b+1)),F(0)) for b in range(pole)]
    moments=[]
    for m in range(2*K-1):
        al=be=F(0)
        c1=F(0)
        for k,H in rs.items():
            t=F(n,2)-k
            for b in range(min(pole-1,m)+1):
                v=comb(m,b)*t**(m-b)
                al+=v*alpha[k][b];be+=v*beta[k][b]
                c1+=v*H[1+b]
        assert c1==0
        if m%2 and r>=j+2 and (r*n)%2==0:assert al==be==0,(m,al,be)
        moments.append((be,al))
    return moments


def det_integer(A):
    A=[row[:] for row in A];n=len(A);prev=1;sign=1
    if not n:return 1
    for k in range(n-1):
        if not A[k][k]:
            t=next((t for t in range(k+1,n) if A[t][k]),None)
            if t is None:return 0
            A[k],A[t]=A[t],A[k];sign=-sign
        p=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                num=p*A[i][j]-A[i][k]*A[k][j]
                assert num%prev==0
                A[i][j]=num//prev
            A[i][k]=0
        prev=p
    return sign*A[-1][-1]


def det_rational(A):
    den=1;B=[]
    for row in A:
        d=1
        for v in row:d=lcm(d,F(v).denominator)
        B.append([int(v*d) for v in row]);den*=d
    return F(det_integer(B),den)


def hankel_poly(moments,K):
    vals=[det_rational([[moments[i+j][0]+x*moments[i+j][1] for j in range(K)] for i in range(K)]) for x in range(K+1)]
    cur=vals[:];diff=[]
    while cur:
        diff.append(cur[0]);cur=[cur[i+1]-cur[i] for i in range(len(cur)-1)]
    coeff=[F(0)]*(K+1);basis=[F(1)]
    for k,d in enumerate(diff):
        for i,b in enumerate(basis):coeff[i]+=d*b
        nb=[F(0)]*(len(basis)+1)
        for i,b in enumerate(basis):nb[i]-=k*b/F(k+1);nb[i+1]+=b/F(k+1)
        basis=nb
    check=sum(c*F(K+1)**i for i,c in enumerate(coeff))
    assert check==det_rational([[moments[i+j][0]+(K+1)*moments[i+j][1] for j in range(K)] for i in range(K)])
    return coeff


def case(n,K,a=1,r=8,j=5):
    t=time.time();mo=moment_data(n,K,a,r,j);P=hankel_poly(mo,K)
    D=oddden(*P);L1=sum(map(abs,P),F(0));assert L1
    lam=max(n,K-1).bit_length()
    gain=K*(4*((2*a+1)*n+1)+r*(n-n.bit_count())+j-(j+1)*lam)+2*sum(i-i.bit_count() for i in range(K))
    d2=min(vp(c,2) for c in P)
    data={'n':n,'K':K,'a':a,'r':r,'j':j,'logL1_per_n2':logabs(L1)/(n*n),'logDodd_per_n2':log(D)/(n*n),'gain_bound_per_n2':gain*log(2)/(n*n),'finite_bound_margin':(gain*log(2)-logabs(L1)-log(D))/(n*n),'gauss_v2':d2,'nonzero':any(P),'degree':max(i for i,c in enumerate(P) if c),'seconds':time.time()-t}
    return data,P,mo

if __name__=='__main__':
    import sys
    tests=[(1,3,1,8,5),(2,5,1,8,5),(3,7,1,8,5),(4,9,1,8,5),(5,11,1,8,5)]
    records=[]
    for args in tests:
        d,P,mo=case(*args);print(d,flush=True);records.append(d)
        json.dump({'args':args,'coefficients':[str(c) for c in P]},open(f'{WORK}/hankel_%s.json'%('_'.join(map(str,args))),'w'))
    json.dump(records,open(f'{WORK}/hankel_results.json','w'),indent=2)
