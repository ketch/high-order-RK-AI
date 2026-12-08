"""data/openings.json: v0, P, M, L0, L1, L2 with 160 digits for the six openings (openings.py).   b = g v0, g = s^2 - P s + M, u = J^2 v0:  s b - 2 J b = L1 s u + L0 u + L2 J u"""
from openings import *
import json
mp.mp.dps=180; out=[]
for fam,x0 in (('Ib',-.6035),('Ib',.41805),('Ib',1.3753),('IIa',-.6111),('IIa',.1493),('IIa',1.27557)):
    x=root(fam,x0)
    if fam=='Ib': q=[mpf(0),mpf(0),mpf(1),mpf(-2),mpf(1)]; h=tx(q,x); e=(24*x**2-24*x-12)/(8*x**3-11*x**2)
    else: h=J(tx(p3,x)); e=(72*x**3-108*x**2+12*x+12)/(6*x**4-10*x**3+3*x**2)
    v0=[mpf(0),mpf(1)]+[e*h[j]/(j-1) for j in range(2,6)]; P,M,l0,l1,l2=gpoly(v0); L0,L1,L2=l0-2*P,l1+4,l2-4
    g=[M,-P,mpf(1)]; b=polymul(g,v0); u=J(J(v0)); r=add((1,s_(b)),(-2,J(b)),(-L1,s_(u)),(-L0,u),(-L2,J(u))); print(fam,mp.nstr(x,8),"check",mp.nstr(max(map(abs,r)),3),[mp.nstr(t,6) for t in (P,M,L0,L1,L2)])
    out.append(dict(fam=fam,par=mp.nstr(x,160),v0=[mp.nstr(t,160) for t in v0],P=mp.nstr(P,160),M=mp.nstr(M,160),L0=mp.nstr(L0,160),L1=mp.nstr(L1,160),L2=mp.nstr(L2,160)))
json.dump(out,open('data/openings.json','w'),indent=0)
with open('data/openings.txt','w') as f:
    for o in out: f.write(' '.join([o['fam'],o['par']]+o['v0'][1:]+[o[k] for k in ('P','M','L0','L1','L2')])+'\n')
