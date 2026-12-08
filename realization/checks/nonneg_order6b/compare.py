"""tmverify.cpp against model.py: (1) the 17 forms of the system 'own' at 200 random points per case (sorted, since the columns have different orders);
(2) enclosure: values of the forms at random points of random boxes lie above the lower bound and inside center +- radius; (3) feasibility of the 14 conditions of the notes
(columns read off with unit vectors as multipliers from tmverify) equals that of the 13 own conditions at random points."""
import numpy as np,subprocess,model as M
from scipy.optimize import linprog
rng=np.random.default_rng(5)
def ev(s,c,lo,hi,L):
    open('tmp/cmp.txt','w').write(''.join(' '.join(map(repr,map(float,np.r_[a,b,l])))+'\n' for a,b,l in zip(lo,hi,L)))
    return np.array([list(map(float,l.split())) for l in subprocess.run(['tmp/tmv',s,c,'tmp/cmp.txt','eval'],capture_output=True,text=True,check=True).stdout.splitlines()])
def val(c,q,L): A,h=M.matrix(c,q); return np.c_[np.einsum('pkr,pr->pk',A,L),-np.einsum('pr,pr->p',h,L)]
LO=np.array([.52,0,0,0]); WD=np.array([.607,1,1,1])
def slack(A,h,neq):      # smallest t with: equations exact, inequality, variables >= -t/|column|
    n=A.shape[0]; s=abs(A).max(1); A=A/s[:,None]; r=abs(A).max(0); r[r==0]=1; A=A/r; h=h/r
    R=linprog(np.r_[np.zeros(n),1],A_eq=np.c_[A[:,:neq].T,np.zeros(neq)],b_eq=h[:neq],A_ub=np.r_[np.c_[A[:,neq:].T,np.zeros((A.shape[1]-neq,1))],np.c_[-np.eye(n),-np.ones(n)]],b_ub=np.r_[h[neq:],np.zeros(n)],bounds=[(None,None)]*(n+1),method='highs'); return R.fun if R.status==0 else np.nan
for c in('a','b2','b3'):
    q=LO+rng.random((200,4))*WD; L=rng.uniform(-1,1,(200,13)); L[:,-1]=abs(L[:,-1]); o=ev('own',c,q,q,L); v=val(c,q,L); n=v.shape[1]
    d1=abs(np.sort(v[:,:-1])-np.sort(o[:,:2*n-2:2])).max(),abs(v[:,-1]-o[:,2*n-2]).max()
    wd=WD*rng.choice([.02,.1,.25],(200,1))*np.array([.2,1,1,1]); lo=LO+rng.random((200,4))*(WD-wd); o=ev('own',c,lo,lo+wd,L); rad=o[:,1:2*n:2]; ctr=o[:,:2*n:2]; lw=o[:,2*n:]
    perm=None; bad=0; tight=[]
    # match the columns by the values at points
    q0=ev('own',c,lo,lo,L)[:,:2*n:2]; v0=val(c,lo,L); perm=[int(np.argmin(abs(v0-q0[:,[k]]).max(0))) for k in range(n)]; assert abs(v0[:,perm]-q0).max()<1e-8
    mn=np.full((200,n),9e9)
    for _ in range(300):
        s=rng.random((200,4)); s=np.where(rng.random((200,4))<.5,np.round(s),s); x=val(c,lo+s*wd,L)[:,perm]; mn=np.minimum(mn,x); bad+=int((x<lw-1e-10).sum()+(abs(x-ctr)>rad+1e-10).sum())
    print(c,'(1) largest difference %.1e %.1e'%d1,'(2) violations of the enclosure',bad,'of',300*200*n,'; overestimation (sampled minimum - lower bound)/radius: median %.3f'%np.median((mn-lw)/rad))
    q=LO+rng.random((60,4))*WD; A,h=M.matrix(c,q); dis=0; a=[]
    E=np.eye(14)
    for i in range(60):
        o=ev('notes',c,np.tile(q[i],(14,1)),np.tile(q[i],(14,1)),E); m=o.shape[1]//3; F=o[:,:2*m:2]; N14=F[:,:-1].T; h14=-F[:,-1]
        s1,s2=slack(A[i],h[i],12),slack(N14,h14,13); a.append((s1,s2))
    a=np.array(a); print('   (3) smallest t at 60 points: own %.4f, notes %.4f; signs agree: %s'%(np.nanmin(a[:,0]),np.nanmin(a[:,1]),np.array_equal(a[:,0]>1e-9,a[:,1]>1e-9)))
