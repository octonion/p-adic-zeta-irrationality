"""Finite, exact audits. These are not asymptotic nonvanishing proofs."""
from pathlib import Path
WORK = Path(__file__).resolve().parent
from fractions import Fraction as F
from math import lcm,gcd
from pathlib import Path
from hankel_engine import case
from research_engine import vp
import json,sys
sys.set_int_max_str_digits(1000000)

def primitive(P):
    D=1
    for c in P:D=lcm(D,c.denominator)
    a=[int(D*c) for c in P];g=0
    for v in a:g=gcd(g,abs(v))
    return [v//g for v in a]

def no_rational_root_certificate(P):
    a=primitive(P)
    primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113]
    for p in primes:
        if a[-1]%p==0:continue
        vals=[]
        for x in range(p):
            v=0
            for c in a[::-1]:v=(v*x+c)%p
            vals.append(v)
        if all(vals):return {'prime':p,'coefficient_residues':[c%p for c in a],'value_residues':vals}
    return None

if __name__=='__main__':
    certs=[]
    for f in sorted(Path(f'{WORK}').glob('poly_*.json')):
        z=json.load(open(f));P=list(map(F,z['coefficients']));cert=no_rational_root_certificate(P)
        certs.append({'file':f.name,'certificate':cert})
        print(f.name, 'NO RATIONAL ROOT (mod %s)'%cert['prime'] if cert else 'No certificate found; not a nonvanishing conclusion')
    json.dump(certs,open(f'{WORK}/finite_nonvanishing_certificates.json','w'),indent=2)
