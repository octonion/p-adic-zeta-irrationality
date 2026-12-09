#!/usr/bin/env python3
"""Exact finite Smith tests for quadratic, eta-affine scalar covariants.

No irrationality theorem or global rank assertion is made. We use coefficients
of even transvectants of the binary Rees--Bol form. Each coefficient is made
primitive as an integer quadratic polynomial; this only changes fixed scalars.
Python standard library only.
"""
from scalar_smith import *
from math import gcd
from functools import reduce

def falling(n,k):
    return factorial(n)//factorial(n-k) if 0 <= k <= n else 0

def covariant_forms(t,k):
    if not (0 < k <= t and k % 2 == 0):
        raise ValueError('k must be even, with 0 < k <= t')
    rows=[]
    for e in range(2*t-2*k+1):
        coeff={}
        for a in range(t+1):
            b=e+k-a
            if not 0 <= b <= t: continue
            c=sum((-1)**j*comb(k,j)*falling(a,k-j)*falling(t-a,j)
                  *falling(b,j)*falling(t-b,k-j) for j in range(k+1))
            key=(min(a,b),max(a,b))
            coeff[key]=coeff.get(key,0)+c
        coeff={ij:c for ij,c in coeff.items() if c}
        if not coeff: raise ArithmeticError('Unexpected zero covariant coefficient')
        d=reduce(gcd,(abs(c) for c in coeff.values()))
        rows.append({ij:c//d for ij,c in coeff.items()})
    return rows

def expanded_covariants(p,s,D,ell,orders,eta=0,extra=3,cubic=False):
    t=s-1
    orders=tuple(sorted(set(orders)))
    if any(k%2 or not 0 < k <= t for k in orders): raise ValueError('Invalid orders')
    polynomials=[row for k in orders for row in covariant_forms(t,k)]
    if cubic and s != 5: raise ValueError('The implemented cubic test is for s=5')
    m=s+1+len(polynomials)+int(cubic);r=m*(D+1);N=r-1
    B=max(2*s-min(orders) if orders else s,9 if cubic else 0)
    work_prec=(3*s if cubic else 2*s if orders else s)+extra
    f,gs,M=packet(p,s,N,ell,work_prec,eta)
    targetM=ell**(B+extra)
    originals=[scale(g,ell**(B-s),targetM) for g in gs]
    if orders:
        Fs=[scale(gs[t-i],comb(t,i),M) for i in range(s)]
        pairs={ij for row in polynomials for ij in row}
        products={ij:mul(Fs[ij[0]],Fs[ij[1]],M) for ij in pairs}
        div=ell**(2*s-B)
        for row in polynomials:
            v=[0]*(N+1)
            for ij,c in row.items():v=add(v,scale(products[ij],c,M),M)
            assert all(x%div == 0 for x in v), 'Claimed depth bound failed'
            originals.append([(x//div)%targetM for x in v])
    if cubic:
        # gs_j/t! is the binomially translated and weighted raw jet moment.
        # The 3x3 Hankel determinant is invariant for t=4; fixed t!^3 is a unit.
        def triple(i,j,k): return mul(mul(gs[i],gs[j],M),gs[k],M)
        v=add(triple(0,2,4),scale(triple(0,3,3),-1,M),M)
        v=add(v,scale(triple(1,1,4),-1,M),M)
        v=add(v,scale(triple(1,2,3),2,M),M)
        v=add(v,scale(triple(2,2,2),-1,M),M)
        div=ell**(3*s-B)
        assert all(x%div==0 for x in v), 'Cubic depth bound failed'
        originals.append([(x//div)%targetM for x in v])
    fs=[power([x%targetM for x in f],d,targetM) for d in range(D+1)]
    cols=[scale(v,ell**B,targetM) for v in fs]
    for g in originals:cols.extend(mul(v,g,targetM) for v in fs)
    assert len(cols)==r
    es=smith_valuations([list(row) for row in zip(*cols)],ell,B+extra)
    loss=sum(max(B-e,0) for e in es)
    return dict(p=p,s=s,D=D,ell=ell,orders=orders,cubic=cubic,eta=eta,m=m,N=N,
        precision=B+extra,scale_exponent=B,smith_counts=dict(sorted(Counter(es).items())),
        negative_length=loss,signed_loss_upper=B*r-sum(es),
        determinant_valuation_exact=all(e < B+extra for e in es),
        normalized_local_cost=2*loss/(m*m*(D+1)))

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('--case',nargs=4,type=int,default=[5,5,8,17]);pa.add_argument('--eta',type=int,default=1);pa.add_argument('--cubic',action='store_true');pa.add_argument('--orders',nargs='*',type=int,default=[2,4]);args=pa.parse_args()
    t=time.time();a=expanded_covariants(*args.case,args.orders,eta=args.eta,cubic=args.cubic);a['seconds']=round(time.time()-t,3);print(json.dumps(a),flush=True)
