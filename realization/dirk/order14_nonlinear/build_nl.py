"""Refine a zero of the 8 linear and 3 tree equations to high precision, build the 20-stage tableau, write it.
usage: DPS=130 python3 build_nl.py ZEROFILE INDEX OUT [k3 k4]   (k3, k4: free diagonal entries of stages 3, 4)"""
import sys,ast
from nl import *
import numpy as np, scipy.linalg as sl, leftW as LW
sol=ast.literal_eval(open(sys.argv[1]).read().strip().split('\n')[int(sys.argv[2])]); br=sol['br']; z=[mpf(x) for x in sol['z']]
i1={};i2={}; LW.leftW(*sol['z'][:4],br=br[0],info=i1); LW.half(*sol['z'][4:11],br=br[1],info=i2); n1=i1['nodes'][4:6]; nr=i2['nodes']; n2=(nr[1],nr[4],nr[5])
pv=[None]*4
def F(z):
    L=leftW(*z[:4],near=n1); b=half(z[4:11],n2); Z=[]
    for i,U in enumerate((L['U6'],L['U7'],b[0],b[1])):
        E,pv[i]=ech(U,pv[i]); Z.append(E)
    A2,C2=build_half(z[4:11],n2,z[11],z[12]); R=tree_eqs(L,A2,C2)
    return [B(f,g) for f in Z[2] for g in Z[1]]+[B(f,g) for f in Z[3] for g in Z[0]]+[R['t'][6]]+R['S']
r=F(z); cols=None
for it in range(12):
    n=max(abs(x) for x in r); print('iter',it,nstr(n,3),flush=True)
    if n<mpf(10)**(-mp.dps*0.75): break
    h=mpf(10)**(-mp.dps//3); ks=range(13) if cols is None else cols; Jac={}
    for k in ks: q=z[:]; q[k]+=h; Jac[k]=[(a-b)/h for a,b in zip(F(q),r)]
    if cols is None:
        Jd=np.array([[float(x) for x in Jac[k]] for k in range(13)]).T; Jd=Jd/np.maximum(abs(Jd).max(1),1e-30)[:,None]; sv=np.linalg.svd(Jd)[1]; print('singular values (rows scaled)',np.array2string(sv,precision=2))
        rows=sorted(list(sl.qr(Jd[:-3].T,pivoting=True)[2][:8])+[len(r)-3,len(r)-2,len(r)-1]); cols=sorted(sl.qr(Jd[rows],pivoting=True)[2][:11]); print('cols',cols,'cond of the 11 x 11 system %.1e'%np.linalg.cond(Jd[np.ix_(rows,cols)]))
    M=mp.matrix(11,11); v=mp.matrix(11,1)
    for i,a in enumerate(rows):
        v[i]=-r[a]
        for k,c in enumerate(cols): M[i,k]=Jac[c][a]
    d=mp.lu_solve(M,v)
    for k,c in enumerate(cols): z[c]+=d[k]
    r=F(z)
print('z',[nstr(x,20) for x in z])
L=leftW(*z[:4],near=n1); a,x,y=z[:3]; ks=[mpf(s) for s in (sys.argv[4:6] or ['0.1','0.15'])]
# left tableau: build_half expects half(p,near); provide the stages of leftW
import hpfun
keep=hpfun.half; hpfun.half=lambda p,near:(L['U6'],L['U7'],L['st']); A1,C1=build_half([mpf(0),a],None,*ks); hpfun.half=keep
A2,C2=build_half(z[4:11],n2,z[11],z[12])
print('left nodes',[nstr(c,6) for c in C1]); print('right nodes (reflected)',[nstr(c,6) for c in C2])
A,C,b=join(A1,C1,A2,C2,14)
print('row sums',nstr(max(abs(sum(r)-c) for r,c in zip(A,C)),3),'max|a|',nstr(max(abs(x) for r in A for x in r),5),'max|b|',nstr(max(abs(x) for x in b),5)); print('b',[nstr(v,6) for v in b])
with open(sys.argv[3],'x') as f:
    f.write('# DIRK, 20 stages; lines: a i j value, b i value; c = A1\n')
    for i,r in enumerate(A):
        for j in range(i+1): f.write(f'a {i+1} {j+1} {nstr(r[j],int(mp.dps*0.7))}\n')
    for i,v in enumerate(b): f.write(f'b {i+1} {nstr(v,int(mp.dps*0.7))}\n')
if len(sys.argv)>6:                # 18 numbers for certify.py
    open(sys.argv[6],'x').write('\n'.join(nstr(v,60) for v in z[:4]+[L['c'][4],L['c'][5]]+z[4:13]+[half(z[4:11],n2)[2][k][2] for k in (1,4,5)])+'\n')
