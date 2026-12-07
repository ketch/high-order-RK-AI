"""Table of stage counts. Reads results.jsonl (methods built and tested) and checks them against the lower bounds. python3 table.py [md]"""
import json,sys
from math import ceil
from theorem_test import count as plain
from plans import load
R={}
for l in open('results.jsonl'):
    r=json.loads(l); R[r['p']]=min(R.get(r['p'],10**9),r['stages'])
D={int(k):v[0] for k,v in json.load(open('dense_plans.json')).items()}; N={k[2]:r['added']+1 for k,r in load().items() if k[0]==0}; N[0]=1
low={1:1,2:2,3:3,4:4,5:6,6:7,7:9,8:11,9:13,10:15,11:17}
def lower(p):
    q=p//2; a=low.get(p) or (5*q-11 if p%2==0 else 5*q-8); return max([a]+[v for k,v in ((40,94),(100,326)) if p>=k])
M1={48:600,64:948,96:1783}                                  # [M], Section "Numbers": counts of its sharper construction (p = 48, 64, 96 only)
M0={4:14,5:21,6:52,7:58,8:76,9:101,10:113,12:200,16:323,20:522,26:792,30:1058,37:1475,50:2441}   # [M], Table 2
known={1:1,2:2,3:3,4:4,5:6,6:7,7:9,8:11,9:13,10:15,11:17,12:'25 (20)',13:'35 (23)',14:'35 (26)'}
bad=[p for p,s in R.items() if s<lower(p)]; assert not bad,bad
rows=[]
for p in sorted(R):
    n=(p-1)//2; e=p-n-2; hh=(p*p-2*p+8)/4 if p%2==0 else None; g=ceil(p/2)**2+1; n2=p//2
    sweep=min((D[q]+N[a]+N[p-2-a] for q in range(max(1,(p-1)//2),max(1,(p-1)//2)+1) for a in range(p-1) if a in N and p-2-a in N),default=None)
    corr=D[n2]+p+N[p-n2-2] if n2 in D and p-n2-2 in N else None
    rows.append((p,lower(p),R[p],plain(p),sweep,corr,int(hh) if hh else '',g,M0.get(p,''),M1.get(p,''),known.get(p,'')))
print("| p | lower bound | **here** | plain (Thm 3) | D(q)+S_lin(p) | D(n)+p+N(p-n-2) | He-Huang | Gragg | [M], finite | [M], sharper | best known |"); print("|"+"---|"*11)
sel=sorted(R) if 'all' in sys.argv else [p for p in sorted(R) if p<=24 or p%2==0 and p<=32 or p%10==0 or p in (48,64,96)]
for r in rows:
    if r[0] in sel: print("| "+" | ".join(str(x) if x is not None else '' for x in r)+" |")
print("first even p with fewer stages than (p^2-2p+8)/4 from there on:",next(p for p in range(4,200,2) if all(r[2]<r[6] for r in rows if r[0]>=p and r[6]!='')))
print("largest p:",max(R),"ratio to p^1.5: %.3f"%(R[max(R)]/max(R)**1.5)); print("D(n):",D); print("N(k):",N)
