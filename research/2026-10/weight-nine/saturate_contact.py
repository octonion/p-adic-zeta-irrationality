"""Saturate the computed integral contact kernel; track the exact index.
No claim of an asymptotic height bound. Hermite normal form certifies
that the new basis is a basis of span_Q(B) intersect Z^d.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
import json,time,sys
from math import prod,gcd,lcm,log
from fractions import Fraction as F
import sympy as s
from research_engine import logabs,oddden
from verify_hankel import no_rational_root_certificate
sys.set_int_max_str_digits(1000000)
for n in map(int,sys.argv[1:] or [1,3]):
    t0=time.time();path=f'{WORK}/contact_n{n}.json';data=json.load(open(path));B=s.Matrix([[int(x) for x in P] for P in data['polynomials']]).T
    from sympy.matrices.normalforms import hermite_normal_form
    H=hermite_normal_form(B.T)
    C=B*H.T.inv()
    assert all(x.q==1 for x in C);C=C.applyfunc(lambda x:s.Integer(int(x)))
    assert hermite_normal_form(C.T)==s.eye(B.cols)
    ds=[int(H[i,i]) for i in range(B.cols)]
    index=abs(int(H.det()))
    # No basis reduction is needed for the saturation certificate.
    R=C.T
    coeff=[F(x)/(index*index) for x in data['determinant_polynomial']]
    den=1
    for x in coeff:den=lcm(den,x.denominator)
    ints=[int(x*den) for x in coeff];g=0
    for x in ints:g=gcd(g,abs(x))
    primitive=[x//g for x in ints]
    out={'n':n,'source_dimension':B.cols,'row_Hermite_diagonal':[str(x) for x in ds],'index':str(index),'saturated_basis':[[str(x) for x in R.row(i)] for i in range(R.rows)],'determinant_polynomial':[str(x) for x in coeff],'primitive_polynomial':[str(x) for x in primitive],'polynomial_scale':str(F(g,den)), 'log_coefficient_l1':logabs(sum(map(abs,coeff),F(0))),'log_odd_denominator':log(oddden(*coeff)), 'log_primitive_height_l1':log(sum(map(abs,primitive))), 'no_rational_root_certificate':no_rational_root_certificate(coeff)}
    json.dump(out,open(f'{WORK}/contact_saturated_n{n}.json','w'),indent=2)
    print(n,'rank',B.cols,'log index',log(index),'sat logL1',out['log_coefficient_l1'],'sat logDodd',out['log_odd_denominator'],'primitive logheight',out['log_primitive_height_l1'],'max basis coeff log',log(max(map(abs,R))),'seconds',time.time()-t0,flush=True)
