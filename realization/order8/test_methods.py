"""Statements of PROOF.md on methods that exist: exact methods modulo a 61-bit prime, Cat(5,6), Cat(6,7), Cat(7,9) points at 90 digits.
Uses the arithmetic and readers of realization/checks (lib.py, cat10/steps.py).  Run from realization/order8:  python3 test_methods.py"""
import sys, os
here=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.join(here,'../checks/cat10')); sys.path.insert(0,'.')
from steps import *
mp.mp.dps=95
dg=lambda K,A:[[K.red(sum((K.conv(q) for q in A[i]),K.conv(0))) if i==j else K.conv(0) for j in range(len(A))] for i in range(len(A))]
mk=lambda K,A,b:Datum(K,[[K.conv(q) for q in r] for r in A],dg(K,A),[K.conv(1)]*len(A),[K.conv(q) for q in b],kmax=6)
def prefix_rows(nm,D):
    """Lemma 3 for every q >= 4 with q+1 <= s: rows on stages 2..q+1 that kill F_q"""
    K=D.K; z=K.iszero
    for q in range(4,min(D.kmax,D.s-1)+1):
        R=D.R(q,q+1); assert len(R)<=1
        if not R: print(f'     {nm}: no row on 2..{q+1} kills F_{q}'); continue
        M=[None]+D.mom(R[0],q); c=D.node[q]
        ty=[n for n,ok in (('o',all(map(z,M[2:]))),('i',all(map(z,M[3:]))),('ii',all(map(z,M[2:q]))),('iii',all(z(M[k+1]-c*M[k]) for k in range(1,q)) and z(D.node[q-1]-c))) if ok]
        print(f'     {nm}: row on 2..{q+1} killing F_{q}: type {ty}'); assert ty and not (q>=5 and ty==['iii'])
def run(nm,D,p):
    K=D.K; z=K.iszero; q=p//2; s=D.s; assert words512(D,p)<1e-40; e,f=D.dims(); d1=D1(D); assert D.irr
    for k in range(1,q+1): assert f[k]>=k-1 and D.sep[k] and e[k]==k+1+f[k]      # Lemma 1 (and separation)
    assert D.lemma2()
    print(f'{nm}: p={p} s={s} D(1)={d1} dim E {e[:q+1]} dim F {f[:q+1]}'); prefix_rows('point',D)
    if not d1: return
    R=D.reflected(); e2,f2=R.dims(); assert R.irr and R.lemma2()
    for k in range(1,q+1): assert f2[k]>=k-1 and R.sep[k] and e2[k]==k+1+f2[k]
    for k in range(0,min(p-1,D.kmax)+1):
        if p-1-k<=D.kmax: assert all(z(dot(K,r[::-1],x)) for r in R.F[k] for x in D.E[p-1-k])
    prefix_rows('reflection',R)
    if p%2: return
    r,x,g,_=support_low(D,q-1); r2,v,oms,_=support_low(R,q-1); last=s+1-r2; om=refl(K,oms); v=v[::-1]
    assert z(g[0]) and not all(map(z,g)) and z(oms[0]) and not all(map(z,oms))
    for a,b_,t in (([1],g,'<om g>'),([0,1],g,'<t om g>'),([1],J(K,g),'<om Jg>')):
        val=intg(K,pmul(K,[K.conv(y) for y in a],pmul(K,om,b_))); print(f'     v in T_{q-1} on 1..{last}, x in E_{q-1} on {r}..{s}: {t} {"= 0" if z(val) else "!= 0"}')
        if last-1<r and t=='<om Jg>' or last<r: assert z(val)
    M=[None]+[intg(K,pmul(K,om,[K.conv(0)]*k+[K.conv(1)])) for k in range(1,q+1)]; assert all(z(a-b_) for a,b_ in zip(M[1:],D.mom(v,q)))
    print(f'     v is on q+{last-q} stages, kills F_{q}; moments zero? {[z(m) for m in M[1:]]}, geometric with the last node? {all(z(M[k+1]-D.node[last-1]*M[k]) for k in range(1,q))}; '
          f'c_{last-1} = c_{last}? {z(D.node[last-1]-D.node[last-2])}; rows on 2..{last-1} killing F_{q-1}: dimension {len(D.R(q-1,last-1))}')
P=2**61-1; run('Butcher (6,7)',mk(Mod(P),*butcher67()),6)
while True:
    P-=2
    if P%4==3 and mp.libmp.isprime(P) and sqrt_mod(21,P): break
K=Mod(P); run('Cooper-Verner (8,11)',mk(K,*cooper_verner(sqrt_mod(21,P),lambda n,d:K.conv(Q(n,d)))),8)
P,A,b=stepanov_mod('../../../data/stepanov15_order10.txt'); run('Stepanov (10,15)',mk(Mod(P),A,b),10)
for nm,p,s,n in (('cat5_6',5,6,4),('cat6_7',6,7,3),('cat7_9',7,9,4)):
    for i in range(n): run(f'{nm}_{i}',mk(MP('1e-45'),*load(f'../points/{nm}_{i}.txt',s)),p)
print('all assertions passed')
