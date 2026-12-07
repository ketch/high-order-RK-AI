"""Dimensions of the defect spaces F_k (columns) and Fh_k (rows) for stored methods (numerical ranks, double precision).
dim Fh_k = dim span{(b w, weight)} - (k+1). Prints h, the dims, the spans, and whether an end column exists."""
import sys, numpy as np, glob
def load(fn):
    L=[l.split() for l in open(fn) if l.strip() and not l.startswith('#')]
    if L[0][0] in('a','b','c','A','B'):
        s=max(int(l[1]) for l in L if l[0].lower() in 'ab'); A=np.zeros((s,s)); b=np.zeros(s)
        for l in L:
            if l[0].lower()=='a': A[int(l[1])-1,int(l[2])-1]=float(l[3])
            elif l[0].lower()=='b': b[int(l[1])-1]=float(l[2])
        return A,b
    v=np.array([float(x) for l in L for x in l])
    s=int(round((-1+np.sqrt(1+8*len(v)))/2)); assert s*(s+1)//2==len(v),(fn,len(v))
    A=np.zeros((s,s)); k=0
    for i in range(s):
        for j in range(i): A[i,j]=v[k]; k+=1
    return A,v[k:]
def orth(M,tol):
    M=M/np.maximum(np.linalg.norm(M,axis=1,keepdims=True),1e-300)
    u,s,vt=np.linalg.svd(M,full_matrices=False); r=int((s>tol*s[0]).sum())
    gap=(s[r-1]/s[0], s[r]/s[0] if r<len(s) else 0); return vt[:r],gap
def dims(A,D,z,K,tol):
    """data (A,D,z), model A->int_0^t, D->t; vectors are (x, coefficients of P in t^i/i! scaling)"""
    n=len(z); deg=K+1
    J=np.zeros((deg+1,deg+1)); T=np.zeros((deg+1,deg+1))
    for i in range(deg): J[i+1,i]=1/(i+1); T[i+1,i]=1
    S=np.concatenate([z,[1.],np.zeros(deg)])[None]; out=[];g=[]
    for k in range(K+1):
        if k:
            X=S[:,:n];P=S[:,n:]
            S=np.vstack([S,np.hstack([X@A.T,P@J.T]),np.hstack([X*D,P@T.T])])
        S,gap=orth(S,tol); out.append(len(S)-(k+1)); g.append(gap[1]/gap[0])
    return out,max(g)
if __name__=='__main__':
    for fn in sys.argv[1:]:
        A,b=load(fn); s=len(b); c=A.sum(1); tol=1e-7
        h=b@A-b*(1-c); 
        F,g1=dims(A,c,np.ones(s),6,tol)
        Fh,g2=dims(A.T[::-1,::-1],(1-c)[::-1],b[::-1],6,tol)
        print(f"{fn.split('/')[-1][:48]:48s} s={s} |h|={abs(h).max():.1e} 1-c_s={1-c[-1]:.1e} F={F[1:]} Fh={Fh[1:]} gaps {g1:.0e} {g2:.0e}")
