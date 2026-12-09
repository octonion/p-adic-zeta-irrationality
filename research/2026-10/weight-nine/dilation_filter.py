"""Odd-dilation period filter for pole-order-six Volkenborn moments.
T_delta(F)(y)=delta**(-3)*F(y/delta); (T_delta-1) kills the
order-three summed residue exactly and multiplies the order-five one by
(delta**2-1). No asymptotic irrationality claim.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
from fractions import Fraction as F
from math import comb,log
import json,time,sys
from hankel_engine import partials,HS,hankel_poly
from research_engine import rising,logabs,oddden,vp
from verify_hankel import no_rational_root_certificate
sys.set_int_max_str_digits(1000000)
def moments(n,K,a=1,r=8,delta=3):
    if delta<=1 or delta%2==0:raise ValueError('delta must be an odd integer >1')
    pole=6;j=3;degW=1+r*n-pole*((2*a+1)*n+1)
    if degW+2*K-2>-2:raise ValueError('Insufficient degree room')
    rs=partials(n,a,r,pole);alpha={};beta={}
    for k,H in rs.items():
        alpha[k]=[-860160*(delta**2-1)*H[5+b] if 5+b<=pole else F(0) for b in range(pole)]
        beta[k]=[sum((rising(i,4)*H[i+b]*(F(delta)**(i-3)*HS(delta*k,i+4)-HS(k,i+4)) for i in range(1,pole-b+1)),F(0)) for b in range(pole)]
    mo=[]
    for m in range(2*K-1):
        al=be=c1=F(0)
        for k,H in rs.items():
            t=F(n,2)-k
            for b in range(min(pole-1,m)+1):
                v=comb(m,b)*t**(m-b)
                al+=v*alpha[k][b];be+=v*beta[k][b];c1+=v*H[b+1]
        assert c1==0
        mo.append((be,al))
    return mo

def case(n,K,a=1,r=8,delta=3):
    t=time.time();mo=moments(n,K,a,r,delta);P=hankel_poly(mo,K)
    if not any(P):return {'n':n,'K':K,'a':a,'r':r,'delta':delta,'zero_polynomial':True},P
    lam=max(n,K-1).bit_length()
    gain=K*(6*((2*a+1)*n+1)+r*(n-n.bit_count())+3-4*lam)+2*sum(i-i.bit_count() for i in range(K))
    L1=sum(map(abs,P),F(0));D=oddden(*P)
    cert=no_rational_root_certificate(P)
    out={'n':n,'K':K,'a':a,'r':r,'delta':delta,'logL1_per_n2':logabs(L1)/(n*n),'logDodd_per_n2':log(D)/(n*n),'gain_bound_per_n2':gain*log(2)/(n*n),'finite_bound_margin':(gain*log(2)-logabs(L1)-log(D))/(n*n),'degree':max(i for i,c in enumerate(P) if c),'no_rational_root_prime':None if cert is None else cert['prime'],'seconds':time.time()-t}
    json.dump({'args':[n,K,a,r,delta],'coefficients':[str(c) for c in P],'certificate':cert,'report':out},open(f'{WORK}/dilation_%s.json'%('_'.join(map(str,[n,K,a,r,delta]))),'w'),indent=2)
    return out,P
if __name__=='__main__':
    tests=[(2,4,0,4,3),(2,12,1,8,3),(3,17,1,8,3),(3,14,1,10,3),(3,11,1,12,3)]
    for args in tests:
        d,P=case(*args);print(d,flush=True)
