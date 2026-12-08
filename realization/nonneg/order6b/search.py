"""Branch and bound: for each box a dual vector that stays valid to first order on the box. Writes the leaves to cert_<case>.txt.
Usage: python3 search.py case [maxboxes] [drop: comma separated names of multipliers set to zero, control]"""
import numpy as np, sys, time
from scipy.optimize import linprog
case_=sys.argv[1] if len(sys.argv)>1 else 'a'
if case_.startswith('II'): import model2 as M
elif case_=='ten': import model10 as M      # control
else: import model3 as M
TMIN=1e-5; SHIFT=0.; POINT=None      # controls: shift of the right-hand side, point that a planted solution belongs to
INFL=1.4      # the dual vector is made for a box larger by this factor
COR=np.array([[a,b,c,d] for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for d in (-1,0,1)],float)
Sw=lambda w:(4*w*w-15*w+12)/(3*w*w-12*w+10)/.55          # x1+x2, scaled: measure for the width in w
WT=M.WT
def grads(case,c,h):
    P=[c]
    for d in range(4): s=np.zeros(4); s[d]=h[d]*.5; P+=[c+s,c-s]
    A,r=M.matrix(case,np.array(P)); G=np.concatenate([A,r[:,None,:]],1)          # last row: rhs
    return G[0],np.stack([G[1+2*d]-G[2+2*d] for d in range(4)])                   # value, h_d * derivative
def robust(case,lo,hi,drop=()):
    c=(lo+hi)/2; h=(hi-lo)/2*INFL; V,D=grads(case,c,h); V=V.copy(); V[-1]+=SHIFT; nc=len(V)-1; nd=V.shape[1]
    # variables L (free, |L|<=1 after scaling), u_{d,j} >= |D_dj L|, margin t
    sc=1/np.abs(V).max(0); V=V*sc; D=D*sc
    nu=4*(nc+1); N=nd+nu+1
    I=np.eye(nu)
    Dm=D.reshape(nu,nd); A1=np.hstack([Dm,-I,np.zeros((nu,1))]); A2=np.hstack([-Dm,-I,np.zeros((nu,1))])
    S=np.hstack([np.eye(nc+1)]*4)
    sV=V.copy(); sV[:nc]*=-1; size=np.abs(V).max(1); A3=np.hstack([sV,S,size[:,None]])
    A=np.vstack([A1,A2,A3]); b=np.zeros(len(A)); bd=[(-1,1)]*nd+[(0,None)]*nu+[(None,None)]
    for k in M.POS: bd[k]=(0,1)
    for k in drop: bd[M.NM.index(k)]=(0,0)
    R=linprog(np.r_[np.zeros(N-1),-1],A_ub=A,b_ub=b,bounds=bd,method='highs')
    if R.status!=0: return -1,None,None
    return R.x[-1],R.x[:nd]*sc,np.abs(Dm@R.x[:nd]).reshape(4,nc+1)
def run(case,maxb=1e9,drop=(),write=None,tmin=TMIN,wmin=1e-4):
    st=[(M.LO.copy(),M.HI.copy())]; n=0; leaves=0; smallest=1
    while st:
        lo,hi=st.pop()
        if M.outside(case,lo,hi): continue
        if POINT is not None and not (np.all(lo<=POINT) and np.all(POINT<=hi)): continue
        n+=1
        if n>maxb: return 'LIMIT',n,leaves,(lo,hi)
        t,L,S=robust(case,lo,hi,drop)
        wd=(hi-lo)/(M.HI-M.LO); smallest=min(smallest,wd.max())
        if t>tmin and wd.max()<=.5:
            A,r=M.matrix(case,(lo+hi)/2+COR*(hi-lo)/2*1.1); r=r+SHIFT; ok=(A@L).min()>=0 and (r@L).max()<0
        else: ok=False
        if ok:
            leaves+=1
            if write: write.write(' '.join(map(repr,[*map(float,lo),*map(float,hi)]))+' '+' '.join('%.6g'%v for v in L/np.abs(L).max())+'\n')
            continue
        if wd.max()<wmin: return 'POINT LEFT',n,leaves,(lo,hi)
        wk=wd*WT
        if case!='ten': wk[0]=WT[0]*(Sw(lo[0])-Sw(hi[0]))
        k=int(np.argmax(wk)); mid=(lo[k]+hi[k])/2; h2=hi.copy(); h2[k]=mid; l2=lo.copy(); l2[k]=mid; st+= [(lo,h2),(l2,hi)]
    return 'ALL COVERED',n,leaves,smallest
if __name__=='__main__':
    case=sys.argv[1]; mb=float(sys.argv[2]) if len(sys.argv)>2 else 1e9; drop=tuple(sys.argv[3].split(',')) if len(sys.argv)>3 else (); t=time.time()
    f=None if drop or case=='ten' else open('cert_%s.txt'%case,'w'); print(case,drop,*run(case,mb,drop,f),'%.0f s'%(time.time()-t))
