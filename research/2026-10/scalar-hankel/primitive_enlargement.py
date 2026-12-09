#!/usr/bin/env python3
"""Exact finite tests of the quadratic primitive and its f-integration ladder.
These do NOT prove functional independence or an asymptotic denominator bound.
"""
from scalar_smith import *

def expanded(p,s,D,ell,kmax,eta=0,extra=3):
    # kmax=0 means add Q only; -1 means the original packet.
    m=s+kmax+2 if kmax>=0 else s+1
    r=m*(D+1);N=r-1;B=s+1+max(kmax,0) if kmax>=0 else s;prec=B+extra
    f,gs,M=packet(p,s,N,ell,prec,eta)
    one=[1]+[0]*N
    if kmax>=0:
        sig=[0]*(N+1)
        for d in range(1,N+1):
            for n in range(d,N+1,d):sig[n]+=d
        H=[1]+[(24//(p-1))*(sig[n]-(p*sig[n//p] if n%p==0 else 0))%M for n in range(1,N+1)]
        J=[0]*(N+1);E=[0]*(N+1)
        for d in range(1,N+1):
            if d%p==0:continue
            z=pow(pow(d//ell,s,M),-1,M) if d%ell==0 else ell**s*pow(pow(d,s,M),-1,M)%M
            for n in range(d,N+1,d):
                J[n]=(J[n]+z)%M
                E[n]=(E[n]+pow(n//d,s,M))%M
        A=add(mul(E,J,M),scale(E,eta*ell**s,M),M)
        def divided(a):
            return [0]+[(a[n]*pow(n//ell,-1,M) if n%ell==0 else ell*a[n]*pow(n,-1,M))%M for n in range(1,N+1)]
        Q=divided(A) # ell^(s+1) times the normalized primitive
        new=[scale(Q,ell**kmax,M)]
        for j in range(1,kmax+1):
            Q=divided(mul(H,Q,M))
            new.append(scale(Q,ell**(kmax-j),M))
        gs=[scale(g,ell**(B-s),M) for g in gs]+new
    fs=[power(f,d,M) for d in range(D+1)]
    cols=[scale(v,ell**B,M) for v in fs]
    for g in gs:
        cols.extend(mul(v,g,M) for v in fs)
    assert len(cols)==r and len(cols[0])==r
    es=smith_valuations([list(row) for row in zip(*cols)],ell,prec)
    loss=sum(max(B-e,0) for e in es)
    return dict(p=p,s=s,D=D,ell=ell,kmax=kmax,eta=eta,m=m,N=N,
      precision=prec,scale_exponent=B,smith_counts=dict(sorted(Counter(es).items())),
      negative_length=loss,signed_loss_upper=B*r-sum(es),
      determinant_valuation_exact=all(e<prec for e in es),
      normalized_local_cost=2*loss/(m*m*(D+1)))

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('--case',nargs=4,type=int,default=[5,5,12,17]);pa.add_argument('--eta',type=int,default=0);pa.add_argument('--max-k',type=int,default=4);args=pa.parse_args()
    for k in range(-1,args.max_k+1):
        t=time.time();a=expanded(*args.case,k,eta=args.eta);a['seconds']=round(time.time()-t,3);print(json.dumps(a),flush=True)
