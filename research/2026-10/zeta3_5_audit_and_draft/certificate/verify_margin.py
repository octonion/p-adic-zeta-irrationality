#!/usr/bin/env python3
"""Verify the *numerical* conclusion of the audited Hasse-contact formulas.
This is not a formal verification of the analytic or arithmetic proofs.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import interval_engine as ie


def dec_lo(n, digits=65):
    q=n//(10**(ie.PRECISION_DIGITS-digits))
    return f'{q//10**digits}.{q%10**digits:0{digits}d}'

def dec_hi(n, digits=65):
    divisor=10**(ie.PRECISION_DIGITS-digits)
    q=-((-n)//divisor)
    return f'{q//10**digits}.{q%10**digits:0{digits}d}'

def integral_affine(a,b,lo,hi):
    return a*(hi-lo)+b*(hi*hi-lo*lo)/2

def main():
    xi=F(1001,1000)
    # Compute the four contact integrals, independently of the closed formula.
    small=25*xi
    for j in range(1,5):
        end=min(xi,F(3,j))
        small-=(5-j)*(end-F(j,6)*end*end)
    assert small==18*xi+F(5,3)*xi*xi-F(11,8)
    large=(integral_affine(F(21),F(1,3),xi,F(4,3))
           +integral_affine(F(25),F(-8,3),F(4,3),F(15,7))
           +integral_affine(F(30),F(-5),F(15,7),F(6)))
    tau=(small+large)/18
    assert small==F(10987801,600000)
    assert large==F(2553103993,42000000)
    assert tau==F(3322250063,756000000)
    assert tau==F(13289,3024)+(xi-1)**2/12
    # Also reconstruct the integrand from the five pole-grade capacities.
    for x in [F(1001,1000),F(5,4),F(7,5),F(2),F(9,4),F(3),F(5),F(6)]:
        caps=[F(5)-(b-1)*max(F(0),1-F(6-b,3)*x) for b in range(1,6)]
        actual=sum((min(6-x,z) for z in caps),F(0))
        expected=(21+x/3 if x<=F(4,3) else 25-F(8,3)*x if x<=F(15,7) else 30-5*x)
        assert actual==expected
    pi=ie.pi_bounds(); log3=ie.log_integer_bounds(3)
    lam=ie.interval_sub(ie.interval_mul_int(log3,6),ie.interval_mul_fraction(pi,F(1,5)))
    collision=(0,0)
    layer_records=[]
    for c in [3,6,9]:
        x=F(c,10)
        bracket=ie.interval_sub(ie.acos_fraction_bounds(x),
                    ie.interval_mul_fraction(ie.sqrt_fraction_bounds(1-x*x),x))
        term=ie.interval_mul_fraction(ie.interval_mul(pi,bracket),F(4*ie.euler_phi(c),c*c))
        collision=ie.interval_add(collision,term)
        layer_records.append({'c':c,'lower':dec_lo(term[0]),'upper':dec_hi(term[1])})
    margin=ie.interval_sub(ie.interval_sub(ie.interval_mul_int(lam,5),ie.interval_fraction(6*tau)),collision)
    inner=ie.interval_sub(margin,ie.interval_mul_fraction(log3,F(1,20)))
    assert margin[0]>ie.SCALE*F(34631828,100000000)
    assert inner[0]>ie.SCALE*F(291,1000)
    result={'xi':str(xi),'small':str(small),'large':str(large),'tau':str(tau),
            'log3':[dec_lo(log3[0]),dec_hi(log3[1])],
            'pi':[dec_lo(pi[0]),dec_hi(pi[1])],
            'collision':[dec_lo(collision[0]),dec_hi(collision[1])],
            'margin_limit_radius':[dec_lo(margin[0]),dec_hi(margin[1])],
            'margin_inner_radius_3_power_5_99':[dec_lo(inner[0]),dec_hi(inner[1])],
            'layers':layer_records,
            'scope':'Exact arithmetic and interval checks; mathematical lemmas are proved in the draft.'}
    Path(__file__).with_name('margin_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
