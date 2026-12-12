"""Interval projection of the input polynomial nullspace onto the exact chain flag."""
import sys
from pathlib import Path
from fractions import Fraction
import json
import subprocess
import numpy as np
from scipy.linalg import qr
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/"realization/checks/orders20_23_exact"))
from ballc import jac,newton,krawczyk,R,chk,dot,blow,mid,solve1,mul,small,biggest,least
p=int(sys.argv[1])
base,file={28:(13,"b28w"),29:(12,"P29E_fit"),30:(12,"u30P")}[p]
path=f"realization/moderate/explicit{base}/data/{file}_1.json"
subprocess.run(["git","ls-files","--error-unmatch",path],stdout=subprocess.DEVNULL,check=True,cwd=root)
D=json.loads((root/path).read_text())
e=D["e"]
I=D["I"]
def uncertain(z):return blow(R(z),R("1e-65"))
d=uncertain(D["d"])
mk=[R(0)]+list(map(uncertain,D["marks"]))
xs=list(map(uncertain,D["x"]))
st=[(o,uncertain(y),list(map(R,f))) for o,y,f in D["stages"]]
ys=[y for o,y,f in st]
print("order",p,"minimum stage-node differences (appended stages and chain)",small(least([v-z for j,v in enumerate(ys+xs) for z in (ys+xs)[:j]])))
for j,v in enumerate(ys+xs):
    for z in (ys+xs)[:j]:chk(v-z)
for v in xs:
    for m in mk:chk(1-d*v-m)
for j,m in enumerate(mk):
    for n in mk[:j]:chk(m-n)
    chk(d)
def moments(d,mk,xs):
    w=[R(1)]
    for m in mk:w=mul(w,[1-m,-d])
    psi=[None]*(I+1)
    powers=[(1/d)**k for k in range(e+I+len(mk)+4)]
    for i in range(I,-1,-1):
        psi[i]=[dot(w,[powers[k+j+1]/(k+j+1) for j in range(len(w))]) for k in range(e+2)]
        if i:w=mul(w,[-xs[i-1],R(1)])
    return psi
psi=moments(d,mk,xs)
# t P_(e-1), omitting the zero constant term
F=[f[1:] for o,y,f in st if o==e]
l=e-len(F)
assert l<=I
def select(M):return list(map(int,qr(np.array([[float(mid(x).str(16,False)) for x in r] for r in M]),pivoting=True,mode="economic")[2][:len(M)]))
def square(M,b):
    Y=[solve1([[mid(x) for x in c] for c in zip(*M)],[R(int(i==j)) for i in range(len(M))]) for j in range(len(M))]
    return solve1([[dot(r,c) for c in zip(*M)] for r in Y],[dot(r,b) for r in Y])
def P(i):return psi[i][1:e+1]
def PJ(i):return [psi[i][j+1]/(j+1) for j in range(1,e+1)]
def central(M):return [[mid(x) for x in r] for r in M]
# The final cut can impose constraints on the chain nodes themselves.
excess=2*l+1-e
def conditions(ps,j):
    return [ps[i][1:e+1] for i in range(j+1)]+[[ps[i][k+1]/(k+1) for k in range(1,e+1)] for i in range(1,j+1)]
hard={}
if excess>0:
    baseline=[R(D["d"])]+list(map(R,D["x"]))
    centers=list(map(mid,mk))
    basepsi=moments(baseline[0],centers,baseline[1:])
    mat=F+[basepsi[i][1:e+1] for i in range(1,l+1)]
    for j in range(e-l,l+1):
        N=conditions(basepsi,j)
        homogeneous=[i for i in range(len(N)) if i!=j]
        dimension=e-l+j
        ii=[homogeneous[i] for i in select(list(zip(*[N[i] for i in homogeneous])))[:dimension-1]]+[j]
        jj=select([N[i] for i in ii])
        ref=square(mat,[R(int(i==len(F)+j-1)) for i in range(e)])
        hard[j]=(ii,jj,list(map(mid,ref)))
    def adjusted(N,j):
        ii,jj,ref=hard[j]
        rhs=[R(int(i==j))-dot(N[i],ref) for i in ii]
        change=square([[N[i][k] for k in jj] for i in ii],rhs)
        u=ref[:]
        for i,v in zip(jj,change):u[i]=u[i]+v
        return u
    def residual(params,marks):
        ps=moments(params[0],marks,params[1:])
        rr=[]
        for j,(ii,jj,ref) in hard.items():
            N=conditions(ps,j);u=adjusted(N,j)
            rr.extend(dot(r,u) for i,r in enumerate(N) if i not in ii)
        return rr
    _,der=jac(lambda v:residual(v,centers),baseline)
    active=select(der)
    def embed(v):
        par=baseline[:]
        for i,a in zip(active,v):par[i]=a
        return par
    z=newton(lambda v:residual(embed(v),centers),[baseline[i] for i in active],3)
    marked=[blow(a,R("1e-100")) if i else R(0) for i,a in enumerate(centers)]
    sol=krawczyk(lambda v:residual(embed(v),marked),z,"1e-54")
    par=embed(sol);d=par[0];xs=par[1:];mk=marked
    psi=moments(d,mk,xs)
    print("active chain parameters (0=d, 1..I=nodes)",active)
# Reference basis also normalized at later chain rows. Prefix ranks then follow.
M=F+[P(i) for i in range(1,l+1)]
U=[]
for j in range(1,l+1):
    u=square(central(M),[R(int(i==len(F)+j-1)) for i in range(e)])
    # Preserve the normalization on earlier rows, and impose the two required kernels.
    N=[P(i) for i in range(j+1)]+[PJ(i) for i in range(1,j+1)]
    target=[R(int(i==j)) for i in range(len(N))]
    if j in hard:
        u=adjusted(N,j)
        U.append(u)
        continue
    ix=select(N)
    assert len(ix)==len(N)
    dv=square([[r[i] for i in ix] for r in N],[b-dot(r,u) for r,b in zip(N,target)])
    for i,v in zip(ix,dv):u[i]=u[i]+v
    U.append(u)
M=U;ix=select(M);T=[[r[i] for i in ix] for r in M];err=[]
for f in F:
    dv=square(T,[-dot(u,f) for u in U])
    err.extend(dv)
    for i,v in zip(ix,dv):f[i]=f[i]+v
s=select(F);square([[r[i] for i in s] for r in F],[R(0)]*len(F))
print("chain cuts",l,"then",I-l,"full-span steps; maximum change to a top functional",small(biggest(err)))
assert biggest(err)<R("1e-25")
