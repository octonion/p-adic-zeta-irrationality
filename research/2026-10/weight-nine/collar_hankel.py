"""Hankelize the original six-block construction by adding outer poles.
Exact finite screening; no asymptotic theorem.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
from fractions import Fraction as F
from math import prod,comb,log
from hankel_engine import HS,hankel_poly
from research_engine import rising,logabs,oddden
from verify_hankel import no_rational_root_certificate
import json,time,sys
sys.set_int_max_str_digits(1000000)
def case(n,c,outer=4,starts=(5,7,7,9,11,13),layers=(0,2,4,6),K=None):
    assert n%40==0
    blocks=[list(range(v*n//40,(40-v)*n//40)) for v in starts]
    exps={k:(outer if k<0 or k>n else sum(v*n//40<=k<=(40-v)*n//40 for v in layers)) for k in range(-c,n+c+1)}
    N=sum(map(len,blocks));A=sum(exps.values());deg=1+N-A
    if K is None:K=(-deg)//2
    assert deg+2*K-2<=-2
    rs={};t0=time.time()
    for k,order in exps.items():
        cent=2*k==n
        C=F(prod(2*(h-k)+1 for block in blocks for h in block),2**N*prod((t-k)**e for t,e in exps.items() if t!=k))*(2 if cent else n-2*k)
        sig=[F(0)];u=[F(1)]
        for j in range(1,order-int(cent)):
            v=sum((F(2,2*(h-k)+1)**j for block in blocks for h in block),F(0))-sum((e*F(1,t-k)**j for t,e in exps.items() if t!=k),F(0))
            if not cent:v+=F(2,n-2*k)**j
            sig.append(v);u.append(sum(((-1)**(b-1)*sig[b]*u[j-b] for b in range(1,j+1)),F(0))/j)
        H=[F(0)]*5
        for i in range(1,order+1):
            e=order-i-int(cent)
            if e>=0:H[i]=C*u[e]
        rs[k]=H
    al={};be={}
    for k,H in rs.items():
        al[k]=[-10321920*H[3+b] if 3+b<5 else F(0) for b in range(4)]
        be[k]=[sum((rising(i,6)*H[i+b]*HS(k,i+6) for i in range(1,5-b)),F(0)) for b in range(4)]
    mo=[]
    for m in range(2*K-1):
        a=b=c1=F(0)
        for k,H in rs.items():
            t=F(n,2)-k
            for z in range(min(m,3)+1):
                v=comb(m,z)*t**(m-z);a+=v*al[k][z];b+=v*be[k][z];c1+=v*H[z+1]
        assert c1==0;mo.append((b,a))
    P=hankel_poly(mo,K);D=oddden(*P);L1=sum(map(abs,P),F(0))
    lam=max(max(map(len,blocks)),K-1).bit_length()
    gain=K*(A+sum(len(B)-len(B).bit_count() for B in blocks)+5-6*lam)+2*sum(i-i.bit_count() for i in range(K))
    out={'n':n,'collar':c,'outer':outer,'K':K,'starts':starts,'layers':layers,'logL1_per_n2':logabs(L1)/(n*n),'logDodd_per_n2':log(D)/(n*n),'gain_bound_per_n2':gain*log(2)/(n*n),'gap':(gain*log(2)-logabs(L1)-log(D))/(n*n),'seconds':time.time()-t0}
    json.dump({'report':out,'coefficients':[str(v) for v in P]},open(f'{WORK}/collar_{n}_{c}_{outer}_{len(starts)}.json','w'),indent=2)
    return out
if __name__=='__main__':
    for c in (1,2,4):print(case(40,c),flush=True)
