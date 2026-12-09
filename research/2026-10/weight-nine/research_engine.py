"""Exact rational Volkenborn experiments; no irrationality theorem is asserted.

Fraction arithmetic constructs local partial fractions, independently of numerical
potential estimates. The correction uses (i)_(j+1), not (i)_(j+2).
"""
from fractions import Fraction as F
from math import prod, gcd, lcm, log, factorial
from functools import lru_cache
import json, time


def vp(x, p):
    if not x: return float('inf')
    x=F(x)
    def v(a):
        c=0
        while a%p==0: a//=p; c+=1
        return c
    return v(x.numerator)-v(x.denominator)


def logabs(x):
    return log(abs(x.numerator))-log(x.denominator) if x else float('-inf')


def oddden(*xs):
    d=1
    for x in xs: d=lcm(d,x.denominator)
    return d//(d&-d)


def rising(i,k): return prod(range(i,i+k))

@lru_cache(None)
def harmonic_half(m,s):
    return sum((F(2,2*h+1)**s for h in range(m)),F(0))


def residues(n, starts=(5,7,7,9,11,13), layers=(0,2,4,6), grid=40):
    """Pole layers [b*n,(1-b)*n], numerator half-integer blocks [eta*n,(1-eta)*n).
    Return residues at all nodes, exploiting reflection only after independent sums.
    """
    if n%grid: raise ValueError('n must be divisible by grid')
    starts=tuple(starts); layers=tuple(layers)
    cs=[range(v*n//grid,(grid-v)*n//grid) for v in starts]
    a=[sum(v*n//grid<=k<=(grid-v)*n//grid for v in layers) for k in range(n+1)]
    N=sum(map(len,cs)); A=sum(a)
    if (N+A)%2: raise ValueError('Need odd reflection symmetry')
    out={}
    for k in range(n//2+1):
        ak=a[k]
        if not ak: continue
        cent=(2*k==n)
        pp=prod(2*(c-k)+1 for block in cs for c in block)
        den=2**N*prod((t-k)**a[t] for t in range(n+1) if t!=k)
        C=F(pp,den)*(2 if cent else n-2*k)
        M=ak-1-int(cent)
        sig=[F(0)]
        for j in range(1,M+1):
            s=sum((F(2,2*(c-k)+1)**j for block in cs for c in block),F(0))
            s-=sum((a[t]*F(1,t-k)**j for t in range(n+1) if t!=k),F(0))
            if not cent: s+=F(2,n-2*k)**j
            sig.append(s)
        u=[F(1)]
        for j in range(1,M+1):
            u.append(sum(((-1)**(r-1)*sig[r]*u[j-r] for r in range(1,j+1)),F(0))/j)
        out[k]={}
        for i in range(1,ak+1):
            j=ak-i-int(cent)
            out[k][i]=C*u[j] if 0<=j<len(u) else F(0)
        if not cent:
            out[n-k]={i:(-1)**(i+1)*r for i,r in out[k].items()}
    csums={i:sum((d.get(i,F(0)) for d in out.values()),F(0)) for i in range(1,len(layers)+1)}
    if A-N>=3: assert csums[1]==0, 'Residue theorem failed'
    for i in range(2,len(layers)+1,2): assert csums[i]==0,'Reflection failed'
    return out,csums,N,A


def forms(n,rs,csums,j=5):
    if not j%2: raise ValueError('j must be odd')
    rho=F(0)
    for k,d in rs.items():
        if k>=n//2: continue
        m=n//2-k
        for i,r in d.items():
            exponent=i+j+1
            rho-=2*rising(i,j+1)*r*((-1)**exponent)*harmonic_half(m,exponent)
    coeff={i+j+1:-rising(i,j+1)*2**(i+j+1)*c for i,c in csums.items() if c and (i+j)%2==0}
    return rho,coeff


def configuration(n,starts,layers=(0,2,4,6),grid=40,j=5):
    rs,cs,N,A=residues(n,tuple(starts),tuple(layers),grid)
    rho,z=forms(n,rs,cs,j)
    D=oddden(rho,*z.values())
    grow=max(logabs(rho),*(logabs(v) for v in z.values()))/n
    density=(N+A-len(layers))/n
    return {'n':n,'starts':list(starts),'layers':list(layers),'j':j,'N':N,'A':A,
            'den':log(D)/n,'growth':grow,'gain':density*log(2),
            'proxy':log(D)/n+grow-density*log(2),
            'targets':list(z),'rho':rho,'coeff':z,'D':D}

if __name__=='__main__':
    for starts,layers in [((5,7,7,9,11,13),(0,2,4,6)),((10,)*8,(0,0,0,0)),((7,9,10,11,12,13,14,16),(0,2,4,6)),((8,10,10,11,12,13,14,14),(0,2,4,6))]:
        for n in (40,80):
            t=time.time();r=configuration(n,starts,layers)
            print({k:v for k,v in r.items() if k not in ('rho','coeff','D')},'seconds',time.time()-t,flush=True)
