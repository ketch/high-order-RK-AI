"""own comparison: fixed steps, mpmath 45 digits; Kepler e=0.3 one period (exact: initial value) and Lotka-Volterra-type/pendulum vs fine reference"""
import sys
from mpmath import mp,mpf,pi,sin,cos,sqrt
mp.dps=45
def load(f):
    a={};b={};n=0
    for l in open(f):
        w=l.split()
        if not w or w[0][0]=='#': continue
        if w[0]=='a': a.setdefault(int(w[1])-1,[]).append((int(w[2])-1,mpf(w[3]))); n=max(n,int(w[1]))
        elif w[0]=='b': b[int(w[1])-1]=mpf(w[2]); n=max(n,int(w[1]))
    return n,[[ (j,v) for j,v in a.get(i,[]) if v] for i in range(n)],[(i,v) for i,v in b.items() if v]
def kep(y): r3=(y[0]**2+y[1]**2)**mpf(1.5); return [y[2],y[3],-y[0]/r3,-y[1]/r3]
def pen(y): return [y[1],-sin(y[0])]
def lv(y): return [y[0]*(1-y[1]),y[1]*(y[0]-1)]
def run(M,f,y,T,N):
    n,A,b=M; h=T/N
    for _ in range(N):
        K=[]
        for i in range(n): K.append(f([u+h*sum(v*K[j][q] for j,v in A[i]) for q,u in enumerate(y)]))
        y=[u+h*sum(v*K[i][q] for i,v in b) for q,u in enumerate(y)]
    return y
e=mpf('0.3'); P=[('Kepler e=0.3',kep,[1-e,mpf(0),mpf(0),sqrt((1+e)/(1-e))],2*pi),('pendulum',pen,[mpf(1),mpf(1)],mpf(6)),('Lotka-Volterra',lv,[mpf(2),mpf(1)],mpf(6))]
Ms=[(f.split('/')[-1],load(f)) for f in sys.argv[1:]]
for name,f,y0,T in P:
    ref=y0 if name[0]=='K' else run(Ms[0][1],f,y0,T,160)
    print(name)
    for mn,M in Ms:
        out=[]
        for nf in (475,950,1900):
            N=max(1,round(nf/M[0])); y=run(M,f,y0,T,N); out.append('%d: %.1e'%(N*M[0],float(max(abs(u-v) for u,v in zip(y,ref)))))
        print('  %-28s'%mn,'  '.join(out),flush=True)
