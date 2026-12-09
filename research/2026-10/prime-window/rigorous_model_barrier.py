#!/usr/bin/env python3
"""Exact rational certificates that the **computed bound** from the
conditional scalar-contact cost + the existing modular energy template cannot
certify 15 of the 22 targets. This is a no-go for those estimates, NOT a
no-go theorem for irrationality or for stronger local arithmetic methods.
"""
from fractions import Fraction as F
from math import factorial
from conditional_22_screen import arithmetic

UP={2:F(7,10),3:F(11,10),5:F(161,100)}
for p,cap in UP.items():
    # exp(cap)>p from exact truncated positive Taylor series
    partial=sum(cap**k/factorial(k) for k in range(15))
    assert partial>p, (p, partial)
print('PASS: exact Taylor lower bounds certify log 2 < 7/10, log 3 < 11/10, log 5 < 161/100.')
count=0
for p,s in [(2,s) for s in range(9,30,2)]+[(3,s) for s in [7,9,11]]+[(5,5)]:
    tau,_,_=arithmetic(p,s)
    bound=s*12*UP[p]/(p-1)-(s+1)*tau
    assert bound<0,(p,s,bound)
    count+=1
    print(f'(p,s)=({p},{s:>2}) margin <= {bound} < 0 (conditional-model bound)')
assert count==15
print('CERTIFIED: 15/22 conditional-contact-type estimates do not cross the slope threshold with any Y >= 0.')
