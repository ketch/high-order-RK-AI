"""Order 14: zeros of the five reduced equations (../order14_nonlinear2/NOTES.md, Section 5) for one linear solution, dense grid in a bounded domain.
Uses dp.py, grid5.py of that folder (argument FOLDER).   search14.py FOLDER INDEX N8 N6 NU SEED OUT SECONDS LO HI
Of two partners x, y with (1-x)(1-y) + de xy = 0 exactly one lies between the two fixed points of the involution, so x8, x6 are taken there.
LO, HI: bounds for the nodes (of the method) of stages 2', 3', and of the six paired stages."""
import sys,time,os
F=os.path.abspath(sys.argv[1]); sys.path.insert(0,F); cwd=os.getcwd(); os.chdir(F); sys.argv=[sys.argv[0]]+sys.argv[2:]
from grid5 import *
os.chdir(cwd)
@njit
def scan(a,x6g,xg,ug,L,x,t,tar,lo,hi,buf,stat):
    """all Newton runs for one value x8 = a; results in buf (5 unknowns, step)"""
    n=0; c=L[0]; tmp=np.empty((4000,5)); ok=lambda s: lo<=1-c*s<=hi
    for x10 in roots10(a,xg,L,x,t,tar):
        if not (ok(x10) and ok(partner(x10,L[1]))): continue
        for x6 in x6g:
            k=ucurve(x6,a,x10,ug,L,x,t,tar,tmp,0); stat[0]+=k
            for i in range(k):
                y=tmp[i].copy(); s,J,r=step(y,L,x,t,tar); m=np.sqrt(np.sum(s*s))
                if not m<.5: continue
                stat[1]+=1; y2,f,it=newton5(y,L,x,t,tar,60)
                if f<1e-7 and n<len(buf):
                    new=True
                    for q in range(n): new=new and np.max(np.abs(y2-buf[q,:5])/(np.abs(y2)+.1))>1e-5
                    if new: buf[n,:5]=y2; buf[n,5]=f; n+=1
    return n
def fix(de):
    """interval that contains exactly one of two partners (de > 0: no fixed points, (0,1))"""
    return sorted([1/(1+abs(de)**.5),1/(1-abs(de)**.5)]) if de<0 else [0.,1.]
def canon(y,de):
    """one representative of the 8 x 2 choices of partners (for the comparison only)"""
    y=list(y); f=fix(de)
    for i in range(3):
        if not f[0]<y[i]<f[1]: y[i]=partner(y[i],de)
    return np.array(y)
if __name__=='__main__':
    ix,n8,n6,nu,seed=map(int,sys.argv[1:6]); out=sys.argv[6]; T,lo,hi=map(float,sys.argv[7:10]); z=np.load(F+'/linsol.npy')[ix]; L=z[:4].copy(); x=z[4:10].copy(); t=z[10:22].reshape(2,6).copy(); c,de=L[0],L[1]; np.seterr(all='ignore'); rng=np.random.default_rng(seed); t0=time.time()
    f=fix(de)
    def half(n):
        # half of the points uniform in x, half uniform in the partner of x (restricted to the allowed nodes)
        w=f[1]-f[0]; g=f[0]+w*(np.arange(n)+rng.uniform())/n; r=(1-hi)/c,(1-lo)/c; y=r[0]+(r[1]-r[0])*(np.arange(n)+rng.uniform())/n; y=y[(y<f[0])|(y>f[1])]; g=np.sort(np.concatenate([g,(1-y)/((1-y)-de*y)]))
        p=(1-g)/((1-g)-de*g); return g[(1-c*p>=lo)&(1-c*p<=hi)&(1-c*g>=lo)&(1-c*g<=hi)]
    g8=half(n8); g6=half(n6); xg=half(6*n8); ulo,uhi=(1-hi)/c,(1-lo)/c; ug=ulo+(uhi-ulo)*(np.arange(nu)+rng.uniform())/nu; rng.shuffle(g8); S=[]; buf=np.empty((500,6)); stat=np.zeros(2); k=0
    for a in g8:
        if time.time()-t0>T: break
        k+=1; n=scan(a,g6,xg,ug,L,x,t,np.zeros(5),lo,hi,buf,stat)
        for y in buf[:n]:
            q=canon(y[:5],de); nd=1-c*np.concatenate([q,partner(q[:3],de)])
            if any(np.max(abs(q-r)/(abs(q)+.1))<1e-5 for r in S): continue
            S.append(q); s='SOL ix %d step %.1e y %s nodes %.3f %.3f'%(ix,y[5],' '.join('%.16g'%v for v in q),nd.min(),nd.max()); print(s,flush=True); open(out,'a').write(s+'\n')
    print('index',ix,'seed',seed,'x8 values',k,'of',len(g8),'x6 values',len(g6),'points',int(stat[0]),'Newton runs',int(stat[1]),'solutions',len(S),'time %.0f'%(time.time()-t0),flush=True)
