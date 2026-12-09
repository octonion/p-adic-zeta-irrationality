#!/usr/bin/env python3
"""Finite native scalar tests for the zeta_3(5) audit.

All finite rings use exact integers. These tests supplement, and do not
replace, the global modular identities and lattice arguments in the draft.
"""
from pathlib import Path
from native_contact_check import *
import json

def smith_valuations(A,l,precision=6):
 M=l**precision;A=[r[:] for r in A];n=len(A);m=len(A[0]);out=[]
 for k in range(min(n,m)):
  best=min(((val(A[i][j],l,precision),i,j) for i in range(k,n) for j in range(k,m)),default=(precision,0,0))
  v,ri,cj=best
  if v==precision:break
  A[k],A[ri]=A[ri],A[k]
  for row in A:row[k],row[cj]=row[cj],row[k]
  pivot=A[k][k];lv=l**v;umod=M//lv;iu=pow(pivot//lv,-1,umod)
  for i in range(k+1,n):
   if A[i][k]:
    assert A[i][k]%lv==0
    q=(A[i][k]//lv)*iu%umod
    A[i][k:]=[(x-q*y)%M for x,y in zip(A[i][k:],A[k][k:])]
    assert A[i][k]==0
  # row-only lower elimination suffices: other pivot-row entries can be
  # cleared by column shears without altering the trailing block.
  out.append(v)
 return out

def check(D,l,eta):
 N=6*(D+1);M=l**6
 assert N<=l*l
 f,H,x=series(N,M);K=scaled_K(N,l,M,eta)
 derivs=[]
 for k in range(5):derivs.append(K);K=theta(K,M)
 functions=[]
 for r in range(5):
  o=[0]*N
  for k in range(r+1):
   coef=mul(power(x,r-k,M),power(H,2-k,M),M)
   term=mul(coef,derivs[k],M)
   c=(-1)**(4-k)*factorial(4-k)*comb(r,k)
   o=[(a+c*b)%M for a,b in zip(o,term)]
  functions.append(o)
 cols=[];fpow=[1]+[0]*(N-1)
 for a in range(D+1):
  cols.append([l**5*v%M for v in fpow])
  cols.extend(mul(fpow,g,M) for g in functions)
  fpow=mul(fpow,f,M)
 vs=smith_valuations(list(map(list,zip(*cols))),l)
 cost=sum(max(0,5-v) for v in vs)
 nr=max(60,4*l);f0,H0,x0=series(nr,l)
 aa,bb=relation(f0,x0,l,(l+1)//3+4);delta=max(len(aa),len(bb))-1
 r=5*(D+1);k={j:(5-j)*max(0,D-j*delta+1) for j in range(1,6)}
 bound=sum(min(N-l,r-k[6-b]) for b in range(1,6))
 assert cost<=bound,(D,l,eta,cost,bound)
 return dict(D=D,ell=l,eta=eta,jets=N,hasse_degree=delta,denominator_length=cost,proven_bound=bound,raw_tail_bound=5*min(N-l,r),smith_scaled_valuations=vs)

if __name__=='__main__':
 out=[]
 for D,l in [(5,7),(10,11),(20,17),(24,29)]:
  for eta in [0,1]:
   r=check(D,l,eta);out.append(r);print(D,l,eta,r['denominator_length'],r['proven_bound'])
 open(Path(__file__).with_name('native_matrix_results.json'),'w').write(json.dumps(out,indent=2))
