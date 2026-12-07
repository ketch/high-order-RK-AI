"""Extrapolated Euler, Picard, graded Picard, stored tableaux, random systems, controls. Usage: python3 test_methods.py"""
import numpy as np, random, sys, os
from math import prod
from lib import *
p=BIG; random.seed(1); here=os.path.dirname(os.path.abspath(__file__)); root=os.path.join(here,'..','..','..')
I=lambda x:pow(int(x)%p,-1,p)
def run(name,A,C,z,q=p,K=8,diag=True,show=True):
    A=np.array(A,dtype=np.int64); assert not np.triu(A).any(),name
    S=filtration(A,C,z,q,K); r=analyze(S,diag=diag); 
    if show: summary(name,S,r)
    return S,r
def solve(M,b,p):
    m=len(M); W=[[int(x)%p for x in r]+[int(y)%p] for r,y in zip(M,b)]
    for i in range(m):
        k=next(r for r in range(i,m) if W[r][i]); W[i],W[k]=W[k],W[i]; t=pow(W[i][i],-1,p); W[i]=[x*t%p for x in W[i]]
        for r in range(m):
            if r!=i and W[r][i]: t=W[r][i]; W[r]=[(x-t*y)%p for x,y in zip(W[r],W[i])]
    return [r[-1] for r in W]
def euler(seq,order,extra=0):
    m=len(seq); st=[(r,i) for r in range(m) for i in range(seq[r]+extra)]
    h=[I(N) for N in seq]
    key={'run':lambda x:x,'reverse':lambda x:(-x[0],x[1]),'step':lambda x:(x[1],x[0]),'steprev':lambda x:(x[1],-x[0]),
         'time':lambda x:(x[1]/seq[x[0]],x[0])}
    if order=='random':
        pos=[r for r,i in st]; random.shuffle(pos); cnt=[0]*m; new=[]
        for r in pos: new.append((r,cnt[r])); cnt[r]+=1
        st=new
    else: st.sort(key=key[order])
    n=len(st); A=np.zeros((n,n),dtype=np.int64)
    for a,(r,i) in enumerate(st):
        for b_,(r2,i2) in enumerate(st):
            if r==r2 and i2<i: A[a,b_]=h[r]
    c=[i*h[r]%p for r,i in st]
    g=solve([[pow(x,k,p) for x in h] for k in range(m)],[1]+[0]*(m-1),p)     # eliminate h, h^2, ..., h^(m-1)
    b=[g[r]*h[r]%p if i<seq[r] else 0 for r,i in st]
    return A,np.diag(np.array(c,dtype=np.int64)),np.ones(n,dtype=np.int64),b
for nm,seq in {'harmonic 1..10':range(1,11),'harmonic 1..12':range(1,13),'even 2..18':range(2,20,2),'Romberg 1..64':[1,2,4,8,16,32,64],
               'Bulirsch 1,2,3,4,6,8,12,16,24':[1,2,3,4,6,8,12,16,24],'decreasing 12..5':range(12,4,-1)}.items():
    for order in ('run','reverse','step','steprev','time','random','random'):
        A,C,z,b=euler(list(seq),order); show=order in('run','random')
        run(f'Euler {nm}, {order}, columns',A,C,z,show=show); run(f'Euler {nm}, {order}, rows',*rows_system(A,C,b,p),show=show)
def quad(src,dst):           # integrals from 0 to dst_i of Lagrange polynomials at src
    M=[[pow(x,k,p) for x in src] for k in range(len(src))]
    return [solve(M,[pow(y,k+1,p)*I(k+1) for k in range(len(src))],p) for y in dst]
def picard(levels):
    n=sum(map(len,levels)); A=np.zeros((n,n),dtype=np.int64); o=0; off=[]
    for l in levels: off.append(o); o+=len(l)
    for k in range(1,len(levels)): A[off[k]:off[k]+len(levels[k]),off[k-1]:off[k-1]+len(levels[k-1])]=quad(levels[k-1],levels[k])
    b=np.zeros(n,dtype=np.int64); b[off[-1]:]=quad(levels[-1],[1])[0]
    return A,np.diag(np.array([x for l in levels for x in l],dtype=np.int64)),np.ones(n,dtype=np.int64),b
for N,M in ((6,8),(8,8),(9,10)):
    nod=[i*I(N-1)%p for i in range(N)]; A,C,z,b=picard([nod]*M)
    run(f'Picard {N} nodes {M} sweeps, columns',A,C,z); run(f'Picard {N} nodes {M} sweeps, rows',*rows_system(A,C,b,p))
for M in (8,10,12):
    lev=[[random.randrange(2,p) for _ in range(k+1)] for k in range(M)]; lev[0]=[0]
    A,C,z,b=picard(lev); run(f'graded Picard (k+1 random nodes in sweep k), {M} sweeps, columns',A,C,z); run('   rows',*rows_system(A,C,b,p))
# stored tableaux over prime fields
for f in ('F1231_PZ','F13_ZZ','F463_PZ','F73_PP_exceptional'):
    q=int(f.split('_')[0][1:]); d={k:{} for k in('c','eta','b','a')}
    for l in open(f'{root}/realization/checks/order10_short/tableau_{f}.txt'):
        if l[0]!='#': t=l.split(); d[t[0]][tuple(map(int,t[1:-1]))]=int(t[-1])
    n=len(d['c']); v=lambda k:np.array([d[k][(i+1,)] for i in range(n)],dtype=np.int64)
    A=np.zeros((n,n),dtype=np.int64)
    for (i,j),x in d['a'].items(): A[i-1,j-1]=x
    run(f'order 10, 14 stages, {f}, columns',A,np.diag(v('c')),v('eta'),q); run('   rows',*rows_system(A,np.diag(v('c')),v('b'),q),q)
# Stepanov's order-10 method reduced modulo a prime that splits its field
def sqrtm(a,q): 
    a%=q; assert q%4==3; r=pow(a,(q+1)//4,q); return r if r*r%q==a else None
isp=lambda q:all(pow(a,q-1,q)==1 for a in(2,3,5,7,11,13))
q=BIG
while True:
    q-=4                                                   # q = 3 mod 4
    if not isp(q): continue
    s3,s7=sqrtm(3,q),sqrtm(7,q)
    if s3 is None or s7 is None: continue
    al=sqrtm((7+2*s7)*pow(21,-1,q),q)
    if al is None: continue
    s21=s3*s7%q; be=s21*pow(21*al,-1,q)%q; assert (be*be*21-7+2*s7)%q==0; break
vals=[]
for l in open(f'{root}/data/stepanov15_order10.txt'):
    t=list(map(int,l.split()))
    if t: vals.append(sum(a*b for a,b in zip(t,(1,s3,s7,s21,al,be,s7*al,s7*be)))*pow(t[8],-1,q)%q)
n=15; assert len(vals)==30+105; A=np.zeros((n,n),dtype=np.int64); it=iter(vals[30:])
for i in range(n):
    for j in range(i): A[i,j]=next(it)
C=np.diag(np.array(vals[:15],dtype=np.int64)); z=np.ones(n,dtype=np.int64); assert all((A.sum(1)-np.diag(C))%q==0)
run(f'Stepanov order 10, 15 stages, mod {q}, columns',A,C,z,q); run('   rows',*rows_system(A,C,vals[15:30],q),q)
# random systems, also with few distinct nodes and sparse A
cnt={};tot=0
for t in range(1500):
    n=random.randrange(6,26); nod=[random.randrange(p) for _ in range(random.randrange(2,9))]
    dens=random.choice((.2,.4,1)); A=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        for j in range(i):
            if random.random()<dens: A[i,j]=random.randrange(p)
    C=np.diag(np.array([random.choice(nod) for _ in range(n)],dtype=np.int64)); z=np.array([random.choice((0,1,random.randrange(p))) for _ in range(n)]); z[0]=1
    S,r=run('',A,C,z,K=6,show=False); tot+=len(r)
    for x in r:
        if x[0]==2:
            for d_ in x[3]: cnt[d_]=cnt.get(d_,0)+1
print('random systems: instances',tot,' histogram of (|D cap I|,f):',dict(sorted(cnt.items())))
# controls
m=10; A=np.zeros((m,m),dtype=np.int64); C=A.copy()
for i in range(m-1): A[i+1,i]=I(i+1); C[i+1,i]=1
z=np.zeros(m,dtype=np.int64); z[0]=1
S,r=run('control K[t]/t^10 (C nilpotent)',A,C,z,diag=False); print('   (j, blocks with (|D|,f)):',[(x[1],x[3]) for x in r if x[0]==2])
for N in (10,60):
    A=np.tril(np.ones((N,N),dtype=np.int64),-1); C=np.diag(np.arange(N)); S=filtration(A,C,np.ones(N,dtype=np.int64),p,6)
    v=A@C@np.ones(N,dtype=np.int64)*2-(C@C).sum(1); assert (v==-np.arange(N)).all()
    print(f'control Euler constant step, {N} steps: well defined to degree',S['kmax'],' (2AC-C^2)z = -h C z checked')
