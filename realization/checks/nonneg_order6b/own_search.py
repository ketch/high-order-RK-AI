"""Own certificates. For each box one dual vector from a linear program that asks for the inequalities at the 16 corners of a box larger by the factor INFL and at the center (system 'own', 13 conditions).
usage: python3 own_search.py case out.txt taumin INFL depth.  Boxes without a vector are bisected. Nothing here is trusted: see tmverify.cpp, cover.py."""
import sys,time,itertools,numpy as np
from scipy.optimize import linprog
import model as M
INFL=float(sys.argv[4]) if len(sys.argv)>4 and __name__=='__main__' else 1.3
PT=INFL*np.array(list(itertools.product((-1,1),repeat=4))+[(0,0,0,0)],float)
def dual(A,h,drop=()):
    """A (points, columns, rows), h (points, rows): maximize tau with A L >= tau |A|, -h L >= tau |h|, |L| <= 1 (rows scaled)"""
    sc=1/np.maximum(np.abs(A).max((0,1)),np.abs(h).max(0)); A=A*sc; h=h*sc; n=A.shape[-1]
    K=np.concatenate([-A.reshape(-1,n),h]); size=np.r_[np.linalg.norm(A,axis=-1).ravel(),np.linalg.norm(h,axis=-1)]
    R=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[K,size],b_ub=np.zeros(len(K)),bounds=[(0,0) if i in drop else (-1,1) for i in range(n-1)]+[(0,1),(None,1)],method='highs')
    if R.status!=0: return -1,None
    
    if R.x[-1]<=1e-9: return R.x[-1],None
    L=R.x[:n]*sc; return R.x[-1],L/np.abs(L).max()
LO=np.array([.52,0,0,0]); HI=np.array([1.1271,1,1,1]); WT=np.array([4,.9,1.1,.5])
def run(case,out,taumin,shift=0.,point=None,wmin=1e-3,maxb=10**9,drop=()):
    st=[(LO,HI)]; n=k=0; worst=9
    while st:
        lo,hi=st.pop()
        if case!='a' and lo[2]>=hi[1]: continue
        if point is not None and not(np.all(lo<=point) and np.all(point<=hi)): continue
        n+=1; d=(hi-lo)/(HI-LO)
        if n>maxb: return 'limit',n,k,worst
        if d.max()<=.5:
            A,h=M.matrix(case,(lo+hi)/2+PT*(hi-lo)/2); tau,L=dual(A,h+shift,drop)
            if tau>=taumin:
                k+=1; worst=min(worst,tau)
                if out: out.write(' '.join(map(repr,[*map(float,lo),*map(float,hi)]))+' '+' '.join('%.9f'%x for x in L)+'\n')
                continue
        if d.max()<wmin: return 'point left %s'%((lo+hi)/2),n,k,worst
        j=int(np.argmax((hi-lo)*WT)); m=(lo[j]+hi[j])/2; a=hi.copy(); a[j]=m; b=lo.copy(); b[j]=m; st+=[(lo,a),(b,hi)]
    return 'done',n,k,worst
def rounds(case,out,taumin,depth):
    """Rounds: linear program for each box, verification of the new leaves with tmverify (at most `depth` bisections); leaves that are not verified are bisected and treated again."""
    import subprocess
    todo=[(LO,HI)]; good=[]; r=0; tmp='tmp/round_%s.txt'%case
    while todo:
        r+=1; new=[]; st=todo; todo=[]; n=0
        while st:
            lo,hi=st.pop(); n+=1
            if case!='a' and lo[2]>=hi[1]: continue
            d=(hi-lo)/(HI-LO); tau,L=-1,None
            if d.max()<=.5: A,h=M.matrix(case,(lo+hi)/2+PT*(hi-lo)/2); tau,L=dual(A,h)
            if tau>=taumin: new.append((lo,hi,' '.join(map(repr,[*map(float,lo),*map(float,hi)]))+' '+' '.join('%.9f'%x for x in L)+'\n'))
            elif d.max()<1e-3: print('point left',(lo+hi)/2); return
            else: st+=split(lo,hi)
        open(tmp,'w').writelines(x[2] for x in new)
        o=subprocess.run(['tmp/tmv','own',case,tmp,str(depth)],capture_output=True,text=True).stdout.splitlines()
        assert len(new)==0 or o[-1].startswith('own %s: leaves %d,'%(case,len(new))),o[-1]
        bad={int(l.split()[-1]) for l in o if l.startswith('FAILED')}
        good+=[x[2] for i,x in enumerate(new) if i not in bad]
        for i in bad: todo+=split(*new[i][:2])
        print('round',r,'boxes',n,'new leaves',len(new),'not verified',len(bad),flush=True)
    out.writelines(good); print(case,'leaves',len(good),flush=True)
def split(lo,hi): j=int(np.argmax((hi-lo)*WT)); m=(lo[j]+hi[j])/2; a=hi.copy(); a[j]=m; b=lo.copy(); b[j]=m; return [(lo,a),(b,hi)]
if __name__=='__main__':
    t=time.time()
    with open(sys.argv[2],'x') as f: rounds(sys.argv[1],f,float(sys.argv[3]),int(sys.argv[5]) if len(sys.argv)>5 else 9)
    print('%.0f s'%(time.time()-t))
