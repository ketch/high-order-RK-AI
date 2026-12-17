import sys, numpy as np
CIRC=sys.argv[1]; p_=int(sys.argv[2]); d=int(sys.argv[3]); z=int(sys.argv[4]); N=int(sys.argv[5])
sys.argv=['x',CIRC,str(p_)]
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'modp.py')).read().split("xs=np.arange")[0])
hs=np.arange(1,N+1,dtype=np.int64)*37+11
R,bad=run([d,z,hs],N,outs['tail']); f=R[outs['tail']]
ok=~bad; xs=[int(h) for h in hs[ok]]; ys=[int(v) for v in f[ok]]
n=len(xs)
def trim(a):
    while a and a[-1]==0: a.pop()
    return a
def mul_lin(a,r):  # a*(x-r)
    out=[0]*(len(a)+1)
    for i,c in enumerate(a): out[i+1]=(out[i+1]+c)%p; out[i]=(out[i]-r*c)%p
    return out
def add(a,b):
    m=max(len(a),len(b)); return trim([((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%p for i in range(m)])
def sub(a,b): return add(a,[(-c)%p for c in b])
def mul(a,b):
    if not a or not b: return []
    return trim([int(v)%p for v in np.convolve(np.array(a,dtype=object),np.array(b,dtype=object))])
def divmod_(a,b):
    a=a[:]; q=[0]*max(len(a)-len(b)+1,0); inv_=pow(b[-1],p-2,p)
    while len(a)>=len(b) and a:
        k=len(a)-len(b); c=a[-1]*inv_%p; q[k]=c
        for i,bc in enumerate(b): a[i+k]=(a[i+k]-c*bc)%p
        trim(a)
    return trim(q),a
c=ys[:]
for j in range(1,n):
    for i in range(n-1,j-1,-1):
        c[i]=(c[i]-c[i-1])*pow((xs[i]-xs[i-j])%p,p-2,p)%p
Pint=[c[-1]]
for i in range(n-2,-1,-1): Pint=add(mul_lin(Pint,xs[i]),[c[i]])
M=[1]
for x in xs: M=mul_lin(M,x)
r0,r1=M,Pint; t0,t1=[],[1]
while len(r1)-1>=n//2:
    q,r=divmod_(r0,r1); r0,r1=r1,r; t0,t1=t1,sub(t0,mul(q,t1))
print('points',n,'num deg',len(r1)-1,'den deg',len(t1)-1)
