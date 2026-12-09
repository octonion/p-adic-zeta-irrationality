"""Exact factorial/Mahler-lattice lower bound on the contact determinant.
This is a sufficient lower bound, not an evaluation of the p-adic determinant.
"""
from pathlib import Path
WORK = Path(__file__).resolve().parent
import json,sys,math
from fractions import Fraction as F
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from research_engine import logabs
sys.set_int_max_str_digits(1000000)
def v2(n):
    n=abs(int(n))
    return 10**100 if n==0 else (n&-n).bit_length()-1

def data_for(n):
    data=json.load(open(f'{WORK}/contact_saturated_n{n}.json'))
    ps=[[int(x) for x in P] for P in data['saturated_basis']]
    d=len(ps[0])-1;K=len(ps);rows=[]
    for P in ps:
        vals=[sum(c*(2*t+1)**q*2**(d-q) for q,c in enumerate(P)) for t in range(d+1)]
        row=[]
        while vals:
            row.append(vals[0]);vals=[vals[i+1]-vals[i] for i in range(len(vals)-1)]
        rows.append(row)
    A=[[F(x) for x in row] for row in rows]
    total=0
    for i in range(K):
        candidates=[(v2(A[r][c].numerator)-v2(A[r][c].denominator),r,c) for r in range(i,K) for c in range(i,d+1) if A[r][c]]
        val,r,c=min(candidates);total+=val
        A[i],A[r]=A[r],A[i]
        for row in A:row[i],row[c]=row[c],row[i]
        for r in range(i+1,K):
            t=A[r][i]/A[i][i]
            for c in range(i+1,d+1):A[r][c]-=t*A[i][c]
            A[r][i]=F(0)
    content=total-K*d
    lam=max(n,d).bit_length()
    gain=K*(6*(5*n+1)+6*v2(math.factorial(n))+3-4*lam)+2*content
    out={'n':n,'dimension':K,'polynomial_degree':d,'mahler_lattice_content_v2':content,
         'valuation_lower_bound':gain,'valuation_lower_bound_times_log2':gain*math.log(2),
         'log_coefficient_l1':data['log_coefficient_l1'],'log_odd_denominator':data['log_odd_denominator'],
         'certified_bound_surplus':gain*math.log(2)-data['log_coefficient_l1']-data['log_odd_denominator']}
    return out
if __name__=='__main__':
    out=[data_for(n) for n in (1,3)]
    json.dump(out,open(f'{WORK}/contact_2adic_bounds.json','w'),indent=2)
    for x in out:print(x,flush=True)
