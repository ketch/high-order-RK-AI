"""Rank of the derivative of the six equations sum b t_i t_j = sum b c t_i t_j = 0 on the family that keeps all words and all trees of order <= 12.
t_1, t_2: basis of F_6 = Ann(b w, |w| <= 7), zero on Z = stages 2..7, (t_i at stages 8, 9) = unit vectors.   rank6.py q file [repetitions]"""
import sys, itertools
from ranknl import *
def six(A,b,K,I,p):
    n=len(b); d=len(K); A=np.array(A,dtype=np.int64); b=np.array(b,dtype=np.int64); c=A.sum(1)%p
    dA=np.zeros((d,n,n),dtype=np.int64)
    for k,(i,j) in enumerate(I): dA[:,i,j]=K[:,k]
    db=K[:,len(I):]; dc=dA.sum(2)%p; R=[(b,db)]; lev=[(b,db)]
    for l in range(7):
        new=[]
        for r,dr in lev:
            new.append((r@A%p,(dr@A+np.einsum('i,kij->kj',r,dA))%p)); new.append((r*c%p,(dr*c+r*dc)%p))
        lev=new; R+=new
    # independent rows
    M=np.array([r for r,_ in R]); _,pv=rr(M.T.copy(),p); assert len(pv)==17,len(pv)
    un=[1,2,3,4,5,6,7,8]; S=np.zeros((25,25),dtype=np.int64); S[:17]=M[pv]
    for a,k in enumerate(un): S[17+a,k]=1
    E,q=rr(np.hstack([S,np.eye(25,dtype=np.int64)]),p); assert q==list(range(25)),'t not determined by stages 2..9'; Si=E[:,25:]
    t=[Si[:,17+6],Si[:,17+7]]; dR=np.array([R[k][1] for k in pv])    # 17 x d x n
    dt=[]
    for x in t: v=np.einsum('akn,n->ka',dR,x)%p; dt.append(-(v@Si[:,:17].T)%p)
    val=[]; der=[]
    for (i,j) in ((0,0),(0,1),(1,1)):
        for w,dw in ((np.ones(n,dtype=np.int64),np.zeros((d,n),dtype=np.int64)),(c,dc)):
            tt=t[i]*t[j]%p; val.append(int(b@(w*tt%p)%p)); der.append((db@(w*tt%p)+(dw*b%p)@tt+((dt[i]*t[j]+dt[j]*t[i])%p)@(b*w%p))%p)
    return t,val,np.array(der),dt
def kernel(R,pv,d,p):
    fr=[k for k in range(d) if k not in pv]; N=np.zeros((len(fr),d),dtype=np.int64)
    for a,f in enumerate(fr):
        N[a,f]=1
        for r,q in zip(R,pv): N[a,q]=-r[f]%p
    return N
def low(A,b,K,I,p,N=12):
    """derivatives of all trees of order <= N along K: echelon form"""
    import ranknl
    keep={}; orig=ranknl.rr
    def spy(M,q): r=orig(M,q); keep['R']=r; return r
    ranknl.rr=spy; o=ranknl.treeder(A,b,K,I,p,N); ranknl.rr=orig; return keep['R'],o
if __name__=='__main__':
    from t2gen import complete2
    seen=set()
    q=int(sys.argv[1]); F=Fp(q,11); num=int(sys.argv[3]) if len(sys.argv)>3 else 1
    for l in [l for l in open(sys.argv[2]) if l.startswith('SOL clean')]:
        S,od,nd,fn=parse(l); key=(S['c'],tuple(sorted((S['w0'],S['wp'],S['w1'],S['w2'],S['w3']))),S['d'],S['k'],tuple(nd[:1]+sorted(nd[-3:])))
        if key in seen: continue
        seen.add(key)
        for rep in range(num):
            T,i=complete2(F,l,200)
            if T is None: print(l.split('|')[:2],'not built:',i); continue
            A,b=ordinary(F,T); K,I=tangent(A,b,q); (R,pv),o=low(A,b,K,I,q); N=kernel(R,pv,len(K),q); K2=N@K%q
            print(l.split('|')[0],l.split('|')[1],'\n  nodes',T[1],'\n  violated words',sum(caterpillars(F,T,13)),'trees <= 12 violated',sum(x[2] for x in o),'tangent dimension: words',len(K),', and trees of order <= 12:',len(K2))
            t,val,der,dt=six(A,b,K2,I,q); print('  t_25:',[int(x[24]) for x in t],' six values',val,' rank of the six derivatives',len(rr(der.copy(),q)[1]),flush=True)
