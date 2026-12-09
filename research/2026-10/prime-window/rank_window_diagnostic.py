#!/usr/bin/env python3
"""Exact structural diagnostics, not a proof of irrationality.

Checks the specialization / no-backflow counterexample over F_5,
and computes leading-constant bounds for the genuine scalar highest-pole
residue rank. No analytic inequality or unpublished geometric claim is assumed.
"""
from fractions import Fraction as F
from math import ceil
from collections import defaultdict

P=5
# Polynomial dictionary (f_exp,u_exp,z_exp) -> coefficient mod P.
G={(0,3,1):1, (1,0,2):-1}  # Gamma = u^3 z - f z^2
# Specialize u=f^2, z=f^5. The entire polynomial cancels identically.
def subst(poly, udeg=2, zdeg=5):
    out=defaultdict(int)
    for (f,u,z),a in poly.items():out[f+udeg*u+zdeg*z]=(out[f+udeg*u+zdeg*z]+a)%P
    return {i:a for i,a in out.items() if a%P}

def dz(poly):
    out={}
    for (f,u,z),a in poly.items():
        if z:
            out[f,u,z-1]=(a*z)%P
    return out

assert subst(G)=={}, 'specialization must cancel'
D=subst(dz(G))
assert D=={6:4},D
# If Delta=f^6, Delta * partial_z Gamma specializes to 4 f^12,
# despite Gamma specialization being zero to every order.
assert next(iter(D)) + 6 == 12
print('COUNTEREXAMPLE: Gamma = u^3 z - f z^2 in F_5[f,u,z]')
print('  Gamma(f,f^2,f^5) = 0')
print('  f^6 (partial_z Gamma)(f,f^2,f^5) = - f^12 != 0')
print('  Thus no-backflow with n=13 fails AFTER specialization,')
print('  although formal f-degree Gamma = 1 < 5.')

print('\nHighest-pole rank diagnostic at ell/D ~ 11/10')
print(' p   s    alpha=(s-1)(p+1)/12  max residue rank/D   positive source rank/D   kernel lower/D')
for p,s in [(2,s) for s in range(3,30,2)]+[(3,s) for s in range(3,12,2)]+[(5,3),(5,5),(7,3)]:
    alpha=F((s-1)*(p+1),12)
    # max rank sD but polynomial degree D+(s-1)delta; rough delta~c*ell
    rho=min(F(s),F(1)+alpha*F(11,10))
    kernel=F(s)-rho
    print(f'{p:>2} {s:>3} {str(alpha):>15} {float(rho):>21.3f} {s:>24} {float(kernel):>17.3f}')
print('\nThis concerns ONLY the top-pole residue (grade s).')
print('It says nothing yet about grades s-1,...,1 or the Bost-slopes inequality.')
