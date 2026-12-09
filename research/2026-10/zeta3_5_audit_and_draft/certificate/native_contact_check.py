#!/usr/bin/env python3
"""Finite native scalar tests for the zeta_3(5) audit.

All finite rings use exact integers. These tests supplement, and do not
replace, the global modular identities and lattice arguments in the draft.
"""
from pathlib import Path
from math import comb, factorial

def mul(a,b,M):
 n=len(a);o=[0]*n
 for i,x in enumerate(a):
  if x:
   for j,y in enumerate(b[:n-i]):
    if y:o[i+j]=(o[i+j]+x*y)%M
 return o

def inv(a,M):
 n=len(a);o=[pow(a[0],-1,M)]+[0]*(n-1)
 for k in range(1,n):o[k]=-sum(a[i]*o[k-i] for i in range(1,k+1))*o[0]%M
 return o

def power(a,k,M):
 if k<0:return power(inv(a,M),-k,M)
 o=[1]+[0]*(len(a)-1)
 while k:
  if k&1:o=mul(o,a,M)
  a=mul(a,a,M);k//=2
 return o

def theta(a,M):return [i*x%M for i,x in enumerate(a)]

def series(n,M):
 # H=1+12 sum sigma1(n)q^n-36 sum sigma1(n)q^(3n).
 sig=[0]*n
 for d in range(1,n):
  for j in range(d,n,d):sig[j]+=d
 H=[1]+[(12*sig[i]-(36*sig[i//3] if i%3==0 else 0))%M for i in range(1,n)]
 # f=q prod ((1-q^(3n))/(1-q^n))^12; only integer product operations
 f=[0,1]+[0]*(n-2)
 for k in range(1,n):
  fac=[0]*n
  for j in range(0,(n-1)//k+1):fac[j*k]=comb(11+j,11)%M
  f=mul(f,fac,M)
  if 3*k<n:
   fac=[0]*n
   for j in range(min(12,(n-1)//(3*k))+1):fac[j*3*k]=(-1)**j*comb(12,j)%M
   f=mul(f,fac,M)
 x=[-pow(2,-1,M)*v%M for v in mul(theta(H,M),power(H,-2,M),M)]
 return f,H,x

def nullspace(A,p):
 A=[[x%p for x in r] for r in A];n=len(A);m=len(A[0]);piv=[];r=0
 for j in range(m):
  k=next((k for k in range(r,n) if A[k][j]),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];t=pow(A[r][j],-1,p);A[r]=[v*t%p for v in A[r]]
  for k in range(n):
   if k!=r and A[k][j]:
    t=A[k][j];A[k]=[(a-t*b)%p for a,b in zip(A[k],A[r])]
  piv.append(j);r+=1
  if r==n:break
 out=[]
 for j in range(m):
  if j in piv:continue
  v=[0]*m;v[j]=1
  for i,k in enumerate(piv):v[k]=-A[i][j]%p
  out.append(v)
 return out

def relation(f,x,l,maxdegree):
 M=len(f);one=[1]+[0]*(M-1);fs=[one]
 for i in range(maxdegree):fs.append(mul(fs[-1],f,l))
 for d in range(maxdegree+1):
  cols=[[-v%l for v in a] for a in fs[:d+1]]+[mul(a,x,l) for a in fs[:d+1]]
  ns=nullspace(list(map(list,zip(*cols))),l)
  for v in ns:
   if v[d+1]:
    t=pow(v[d+1],-1,l);v=[z*t%l for z in v]
    return v[:d+1],v[d+1:]
 raise ValueError('no relation')

def polyeval(c,f,M):
 out=[0]*len(f)
 for v in c[::-1]:out=mul(out,f,M);out[0]=(out[0]+v)%M
 return out

def scaled_K(n,l,M,eta):
 o=[eta*l**5%M]+[0]*(n-1)
 for d in range(1,n):
  if d%3==0:continue
  u=d;v=0
  while u%l==0:u//=l;v+=1
  assert v<=1
  a=l**(5-5*v)*pow(pow(u,5,M),-1,M)%M
  for i in range(d,n,d):o[i]=(o[i]+a)%M
 return o

def val(a,l,cap=6):
 if a==0:return cap
 v=0
 while a%l==0:a//=l;v+=1
 return v

if __name__=='__main__':
 import json
 results=[]
 for l in [5,7,11,13,17,19,23,29,31]:
  nr=max(60,4*l);f0,H0,x0=series(nr,l)
  a,b=relation(f0,x0,l,(l+1)//3+4)
  N=min(l*l-1,3*l+12);M=l**6;f,H,x=series(N+1,M)
  aq,bq=polyeval(a,f,M),polyeval(b,f,M)
  phi=[(v-w)%M for v,w in zip(mul(bq,x,M),aq)]
  assert min(val(z,l) for z in phi)>=1
  checks=[]
  for j in range(1,5):
   for eta in [0,1,l+1]:
    K=scaled_K(N+1,l,M,eta);out=[0]*(N+1)
    for k in range(j+1):
     # kth divided derivative of (bX-a)^j at X=x
     coef=mul(power(bq,k,M),power(phi,j-k,M),M)
     coef=mul(coef,power(H,2-k,M),M)
     factor=(-1)**(4-k)*factorial(4-k)*comb(j,k)
     term=mul(coef,K,M)
     out=[(v+factor*w)%M for v,w in zip(out,term)]
     K=theta(K,M)
    v=min(val(z,l) for z in out)
    assert v>=j,(l,j,eta,v)
    checks.append(dict(j=j,eta=eta,scaled_min_valuation=v))
  results.append(dict(ell=l,degree=max(len(a),len(b))-1,a=a,b=b,jet_cutoff=N,checks=checks))
  print('prime',l,'degree',len(a)-1,'passed')
 open(Path(__file__).with_name('native_contact_results.json'),'w').write(json.dumps(results,indent=2))
