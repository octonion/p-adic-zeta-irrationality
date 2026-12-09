"""Independent checks: rational reconstruction and Bernoulli-series 2-adic values."""
from research_engine import residues,forms,vp
from fractions import Fraction as F
from math import prod,comb,log
import sympy as sp
import json,time


def unit_mod(x,mod):
    x=F(x)
    if not x.denominator%2:raise ValueError('Not 2-integral in normalized representation')
    return (x.numerator*pow(x.denominator,-1,mod))%mod


def zeta_unit(s,bits):
    """Return 2(s-1)*zeta_2(s) modulo 2**bits, with a proved series-tail bound.
    The omitted terms have v_2 >= bits by v_2(B_m)>=-1.
    """
    mod=1<<bits;u=0
    for m in range(bits+2):
        b=F(-1,2) if m==1 else F(sp.bernoulli(m))
        if b:
            term=(-1)**m*comb(s+m-2,m)*(1<<m)*b
            u=(u+unit_mod(term,mod))%mod
    return u


def linear_valuation(rho,Z,s,bits=800):
    c=Z/F(2*(s-1));m=min(vp(rho,2),vp(c,2));scale=F(2)**(-m)
    mod=1<<bits;u=zeta_unit(s,bits)
    v=(unit_mod(rho*scale,mod)+unit_mod(c*scale,mod)*u)%mod
    return (m+vp(v,2)) if v else ('at least',m+bits)


def reconstruction(n):
    rs,cs,N,A=residues(n)
    starts=(5,7,7,9,11,13);layers=(0,2,4,6)
    for y in (F(1,3),F(-7,3),F(13,7)):
        num=(2*y+n)*prod(y+F(1,2)+c for v in starts for c in range(v*n//40,(40-v)*n//40))
        den=prod((y+k)**sum(v*n//40<=k<=(40-v)*n//40 for v in layers) for k in range(n+1))
        partial=sum((r/(y+k)**i for k,d in rs.items() for i,r in d.items()),F(0))
        assert num/den==partial
    return rs,cs

if __name__=='__main__':
    t=time.time();rs,cs=reconstruction(40);print('Three exact rational reconstructions: PASS')
    for j in (3,5):
        rho,z=forms(40,rs,cs,j);Z=z[j+4]
        print('derivative',j,'actual v2',linear_valuation(rho,Z,j+4,650), 'v37 rho',vp(rho,37),'v37 target coeff',vp(Z,37),flush=True)
    print('seconds',time.time()-t)
