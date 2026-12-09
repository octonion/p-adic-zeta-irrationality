#!/usr/bin/env python3
"""Exact modular experiments for actual scalar Eisenstein--Eichler packets.
No irrationality theorem is asserted. Computations use q, not an illicit
free torsor: f(q) is retained in every polynomial source column.
Truncated q/f changes are integral unitriangular, preserving Smith data.
"""
from math import comb, factorial
from collections import Counter
import json, time, argparse

def add(a,b,M): return [(x+y)%M for x,y in zip(a,b)]
def scale(a,c,M): return [x*c%M for x in a]
def mul(a,b,M):
    N=len(a); c=[0]*N
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b[:N-i]):
                if bj: c[i+j]+=ai*bj
    return [x%M for x in c]
def inv(a,M):
    N=len(a); c=[0]*N;c[0]=pow(a[0],-1,M)
    for n in range(1,N): c[n]=-sum(a[k]*c[n-k] for k in range(1,n+1))*c[0]%M
    return c
def power(a,n,M):
    if n<0:return power(inv(a,M),-n,M)
    out=[1]+[0]*(len(a)-1)
    while n:
        if n&1:out=mul(out,a,M)
        n//=2
        if n:a=mul(a,a,M)
    return out

def packet(p,s,N,ell,precision,eta=0):
    assert p in (2,3,5,7,13) and ell>s and ell!=p
    assert N<ell*ell
    M=ell**precision; L=N+1; t=s-1; half=t//2
    sig=[0]*L
    for d in range(1,L):
        for n in range(d,L,d):sig[n]+=d
    H=[1]+[(24//(p-1))*(sig[n]-(p*sig[n//p] if n%p==0 else 0)) for n in range(1,L)]
    # f=q exp(sum H_n q^n/n); this recurrence is performed over Z.
    F=[1]+[0]*N
    for n in range(1,L):
        u=sum(H[k]*F[n-k] for k in range(1,n+1))
        assert u%n==0
        F[n]=u//n
    f=[0]+[a%M for a in F[:-1]];H=[a%M for a in H]
    x=scale(mul([n*H[n]%M for n in range(L)],power(H,-2,M),M),-pow(2,-1,M),M)
    K=[0]*L;K[0]=eta*ell**s%M
    for d in range(1,L):
        if d%p==0:continue
        if d%ell==0: z=pow(pow(d//ell,s,M),-1,M)
        else:z=ell**s*pow(pow(d,s,M),-1,M)%M
        for n in range(d,L,d):K[n]=(K[n]+z)%M
    xp=[power(x,j,M) for j in range(s)]
    hp={k:power(H,half-k,M) for k in range(s)}
    raw=[mul(hp[k],[(pow(n,k,M)*K[n])%M for n in range(L)],M) for k in range(s)]
    germs=[]
    for i in range(s):
        v=[0]*L
        for k in range(i+1):
            c=(-1)**(t-k)*factorial(t-k)*comb(i,k)
            v=add(v,scale(mul(xp[i-k],raw[k],M),c,M),M)
        germs.append(v)
    return f,germs,M

def valuation(x,l,cap):
    if not x:return cap
    v=0
    while x%l==0:v+=1;x//=l
    return v

def smith_valuations(A,l,precision):
    """Smith exponents below precision by exact modular elimination."""
    M=l**precision;A=[row[:] for row in A];h=len(A);w=len(A[0]);v=[]
    for k in range(min(h,w)):
        best=precision;pos=None
        for i in range(k,h):
            for j in range(k,w):
                z=valuation(A[i][j],l,precision)
                if z<best: best=z;pos=(i,j)
                if best==0:break
            if best==0:break
        if pos is None:
            v.extend([precision]*(min(h,w)-k));break
        i,j=pos;A[k],A[i]=A[i],A[k]
        if j!=k:
            for row in A:row[k],row[j]=row[j],row[k]
        pe=l**best;u=pow(A[k][k]//pe,-1,M)
        A[k]=[a*u%M for a in A[k]]
        for i in range(k+1,h):
            q=A[i][k]//pe
            if q:
                for j in range(k+1,w):A[i][j]=(A[i][j]-q*A[k][j])%M
            A[i][k]=0
        v.append(best)
    return v

def run(p,s,D,ell,extra=3,eta=0):
    r=(s+1)*(D+1);N=r-1;prec=s+extra
    f,gs,M=packet(p,s,N,ell,prec,eta)
    fs=[power(f,d,M) for d in range(D+1)]
    columns=[]
    # integral scalar block, scaled by ell^s like the other germs
    for v in fs:columns.append(scale(v,ell**s,M))
    for g in gs:
        for v in fs:columns.append(mul(v,g,M))
    A=[list(row) for row in zip(*columns)]
    es=smith_valuations(A,ell,prec)
    return dict(p=p,s=s,D=D,ell=ell,eta=eta,N=N,precision=prec,rank=r,
                smith_counts=dict(sorted(Counter(es).items())),
                negative_length=sum(max(s-e,0) for e in es),
                signed_loss_upper=s*r-sum(es),
                determinant_valuation_exact=all(e<prec for e in es),
                capped_exponents=sum(e==prec for e in es))

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('--case',nargs=4,type=int,metavar=('P','S','D','ELL'));pa.add_argument('--extra',type=int,default=3);pa.add_argument('--eta',type=int,default=0);args=pa.parse_args()
    cases=[tuple(args.case)] if args.case else [(3,5,10,11),(5,5,10,11),(2,9,6,11),(2,7,8,11),(7,3,12,13)]
    for case in cases:
        t=time.time();r=run(*case,extra=args.extra,eta=args.eta);r['seconds']=round(time.time()-t,3);print(json.dumps(r),flush=True)
