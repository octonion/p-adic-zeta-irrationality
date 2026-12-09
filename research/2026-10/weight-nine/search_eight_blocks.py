from pathlib import Path
WORK = Path(__file__).resolve().parent
from research_engine import configuration
import random,json,time
random.seed(921)
cache={}
best=[]
def score(st,ly):
 st=tuple(sorted(st));ly=tuple(sorted(ly))
 key=st,ly
 if key not in cache:
  r=configuration(40,st,ly)
  cache[key]={k:v for k,v in r.items() if k not in ('rho','coeff','D')}
 return cache[key]['proxy'],st,ly
start=time.time()
for restart in range(12):
 st=[7,9,10,11,12,13,14,16];ly=[0,2,4,6]
 cur=score(st,ly)
 for it in range(70):
  a=list(cur[1]);b=list(cur[2]);d=random.choice([-2,-1,1,2])
  if random.random()<.72:
   i,j=random.sample(range(8),2);a[i]+=d;a[j]-=d
  else:
   i=random.randrange(8);j=random.randrange(1,4);a[i]+=d;b[j]+=d
  if min(a)<0 or max(a)>19 or min(b)<0 or max(b)>18:continue
  v=score(a,b);temp=.20*(1-it/70)+.02
  import math
  if v[0]<cur[0] or random.random()<math.exp((cur[0]-v[0])/temp):cur=v
 best.append(cur)
 print('restart',restart,'best',min(best),'time',round(time.time()-start,1),flush=True)
rows=sorted(cache.values(),key=lambda r:r['proxy'])
json.dump(rows[:40],open(f'{WORK}/search_top40.json','w'),indent=2)
print('Confirm at n=120')
for r in rows[:10]:
 q=configuration(120,r['starts'],r['layers'])
 print({k:v for k,v in q.items() if k not in ('rho','coeff','D')},flush=True)
