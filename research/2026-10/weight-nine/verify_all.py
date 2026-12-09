"""Reproduce the short exact checks and audit the stored finite certificates.
No asymptotic irrationality theorem is claimed or checked here.
"""
from pathlib import Path
from fractions import Fraction as F
import json, subprocess, sys
import sympy as sp
from verify_hankel import primitive
from hankel_engine import case
from growing_contact import construct

ROOT=Path(__file__).resolve().parent

def check_certificate(P, cert):
    assert cert is not None
    p=cert['prime'];assert sp.isprime(p)
    a=primitive(P)
    assert a[-1]%p
    assert [c%p for c in a]==cert['coefficient_residues']
    vals=[]
    for x in range(p):
        v=0
        for c in a[::-1]:v=(v*x+c)%p
        vals.append(v)
    assert vals==cert['value_residues']
    assert all(vals)

if __name__=='__main__':
    subprocess.run([sys.executable,str(ROOT/'verify_shift.py')],check=True,cwd=ROOT)
    subprocess.run([sys.executable,str(ROOT/'polynomial_contact.py')],check=True,cwd=ROOT)
    records=json.loads((ROOT/'finite_nonvanishing_certificates.json').read_text())
    count=0
    for entry in records:
        data=json.loads((ROOT/entry['file']).read_text())
        check_certificate(list(map(F,data['coefficients'])),entry['certificate']);count+=1
    print(f'{count} stored projective modular nonvanishing certificates: PASS',flush=True)
    z=json.loads((ROOT/'poly_6_13_1_8_5.json').read_text())
    report,P,moments=case(*z['args'])
    assert P==list(map(F,z['coefficients']))
    print('Independent rerun of 13-by-13 target Hankel determinant: PASS',flush=True)
    fresh=construct(3);stored=json.loads((ROOT/'contact_n3.json').read_text())
    assert fresh['polynomials']==stored['polynomials']
    assert fresh['determinant_polynomial']==stored['determinant_polynomial']
    check_certificate(list(map(F,fresh['determinant_polynomial'])),fresh['no_rational_root_certificate'])
    print('Growing contact n=3, local cancellation, retained target rank, mod-47 nonvanishing: PASS',flush=True)
    for n in (1,3):
        old=json.loads((ROOT/f'contact_n{n}.json').read_text())
        sat=json.loads((ROOT/f'contact_saturated_n{n}.json').read_text())
        index=int(sat['index'])
        assert [F(c)/(index*index) for c in old['determinant_polynomial']]==list(map(F,sat['determinant_polynomial']))
        B=sp.Matrix([[int(v) for v in row] for row in sat['saturated_basis']]).T
        from sympy.matrices.normalforms import hermite_normal_form
        assert hermite_normal_form(B.T)==sp.eye(B.cols)
    print('Saturated contact lattices and exact determinant index corrections: PASS',flush=True)
    print('ALL LISTED FINITE CHECKS PASSED. This is not an irrationality certificate.',flush=True)
