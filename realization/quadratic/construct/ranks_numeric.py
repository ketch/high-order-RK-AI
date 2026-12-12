"""NUMERICAL (float64, rank tolerance 1e-7): stored methods compressed at e: stages, and (rank, dimension of the rows of order j incl. f(0)), j = e..e+3"""
import numpy as np
def load(f):
    L=[l for l in open(f) if l.strip() and l[0]!='#']
    if L[0][0]=='a':
        s=max(int(l.split()[1]) for l in L if l[0]=='b'); A=np.zeros((s,s))
        for l in L:
            if l[0]=='a': _,i,j,v=l.split(); A[int(i)-1,int(j)-1]=float(v)
        return A
    v=[float(x) for x in L]; s=int((-1+(1+8*len(v))**.5)/2+.5); A=np.zeros((s,s)); m=0
    for i in range(s):
        for j in range(i): A[i,j]=v[m]; m+=1
    return A
def comp(A,e):
    c=A.sum(1);W=[np.ones(len(A))];lev=[np.ones(len(A))]
    for k in range(e):
        lev=[x for v in lev for x in (A@v,c*v)]; W+=lev
    X=np.array(W).T; rows=[]
    for i in range(len(A)):
        if np.linalg.matrix_rank(X[rows+[i]]/1,tol=1e-7)>len(rows): rows.append(i)
    L=X@np.linalg.pinv(X[rows],rcond=1e-12); return (A[rows]@L),rows
def lam(A,j):
    n=len(A);c=A.sum(1);lev=[(np.ones(n),np.eye(j+1)[0])];W=lev[:]
    for k in range(j):
        new=[]
        for x,q in lev:
            J=np.zeros(j+1);J[1:]=q[:-1]/np.arange(1,j+1);t=np.zeros(j+1);t[1:]=q[:-1]; new+=[(A@x,J),(c*x,t)]
        lev=new;W+=lev
    X=np.array([x for x,_ in W]).T;H=np.array([q for _,q in W]).T
    rX=np.linalg.matrix_rank(X,tol=1e-7); rS=np.linalg.matrix_rank(np.vstack([X,H]),tol=1e-7); return rX, j+1-(rS-rX), np.linalg.svd(np.vstack([X,H]))[1][[rS-1,min(rS,len(X)+len(H)-1)]]
for f in ['s17_p11_zhang_rkresearch.txt','s15_p10_structgeo_k0.txt','s13_p9_reduced_seed2_57_mp150.txt','s18_p11_exact_lob18_k156A.txt','s20_p11_nsgeo_rad20_k10.txt']:  # s18_p11_exact_lob18_k156A.txt, s20_p11_nsgeo_rad20_k10.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    A=load('../../../search/solutions/'+f)
    for e in (4,5,6):
        B,rows=comp(A,e); print(f[:12],'compressed at',e,'stages',len(B),'(rank,dim Lambda_j) j=e..e+3',[lam(B,j)[:2] for j in range(e,e+4)])
