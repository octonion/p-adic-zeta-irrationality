"""Exact rational experiment for the fifth-derivative shift of Devincenzis' zeta2(7) construction.
No proof of irrationality; computes exact coefficients and odd denominator valuations at finite n.
"""
from fractions import Fraction as F
from math import prod, factorial
from collections import defaultdict
import sys,time,math

def case(n):
    assert n%40==0
    starts=[5,7,7,9,11,13]
    cs=[list(range(v*n//40,(40-v)*n//40)) for v in starts]
    a=[1 if min(k,n-k)*20 < n else 2 if min(k,n-k)*10<n else 3 if min(k,n-k)*20<3*n else 4 for k in range(n+1)]
    assert sum(a)==sum(map(len,cs))+4
    N=sum(map(len,cs))
    residues={}
    for k in range(n//2+1):
        ak=a[k]
        cent=(k==n//2)
        # odd numerator factor products and power 2 of block count
        pp=prod(2*(c-k)+1 for block in cs for c in block)
        den=2**N*prod((t-k)**a[t] for t in range(n+1) if t!=k)
        C=F(pp,den)* (2 if cent else n-2*k)
        sig=[]
        for j in range(1,ak if not cent else max(1,ak-1)):
            s = sum((F(2,2*(c-k)+1)**j for block in cs for c in block),F(0))
            s-=sum((a[t]*F(1,t-k)**j for t in range(n+1) if t!=k),F(0))
            if not cent: s+=F(2,n-2*k)**j
            sig.append(s)
        # coefficients of product of linear factors (one singular factor at center)
        u=[F(1)]
        if sig:
            u.append(sig[0])
        if len(sig)>1:
            u.append((sig[0]**2-sig[1])/2)
        if len(sig)>2:
            u.append((sig[0]**3-3*sig[0]*sig[1]+2*sig[2])/6)
        residues[k]={}
        for i in range(1,ak+1):
            j=ak-i-(1 if cent else 0)
            residues[k][i]=C*u[j] if 0<=j<len(u) else F(0)
    # c3 full sum by reflection, same sign for odd i
    c3=sum((2*residues[k].get(3,0) for k in range(n//2)),F(0))+residues[n//2].get(3,0)
    result=[]
    for j in (3,5):
        rho=F(0)
        for k in range(n//2):
            for h2 in range(1, n-2*k,2):
                h=F(-h2,2)
                z=sum((math.prod(range(i,i+j+2))*v/h**(i+j+1) for i,v in residues[k].items()),F(0))
                rho-=2*z
        Z=-math.prod(range(3,3+j))*((3+j)*2**(4+j))*c3 # J_(3+j) = (3+j)2^(4+j) zeta2(4+j)
        # note from j3: 3*4*5=60; (3+3)*2^7=768
        assert j!=3 or Z==-46080*c3
        result.append((rho,Z))
    return result

def v(num,p):
    if num==0:return float('inf')
    cnt=0
    while num%p==0:num//=p;cnt+=1
    return cnt

def primes(n):
    b=[True]*(n+1)
    for i in range(2,math.isqrt(n)+1):
        if b[i]:
            for j in range(i*i,n+1,i):b[j]=False
    return [i for i in range(3,n+1,2) if b[i]]

if __name__=='__main__':
 for n in map(int,sys.argv[1:] or [40,80,120]):
    s=time.time(); R=case(n)
    print('n',n,'seconds',round(time.time()-s,2),flush=True)
    rows=[]
    for rho,Z in R:
        valuations={q:max(0,-v(rho.numerator,q)+v(rho.denominator,q),-v(Z.numerator,q)+v(Z.denominator,q)) for q in primes(n)}
        logD=sum(e*math.log(q) for q,e in valuations.items())
        growth=max(math.log(abs(float(rho))) if rho else -999,math.log(abs(float(Z))) if Z else -999) if False else max(math.log(abs(rho.numerator))-math.log(rho.denominator),math.log(abs(Z.numerator))-math.log(Z.denominator))
        rows.append(valuations)
        print('  j',3 if len(rows)==1 else 5,'denominator exponent',round(logD/n,5),'growth exponent',round(growth/n,5),'nonzero c3',Z!=0,flush=True)
    print('  prime increments',[(q,rows[1][q]-rows[0][q]) for q in primes(n) if rows[1][q]!=rows[0][q]],flush=True)
