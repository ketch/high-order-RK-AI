"""Follow the two-parameter family of methods from a stored zero and reduce the size of the coefficients.
Moves: a step in the null space of the 3 x 4 Jacobian of the equations of nl3.py, then Newton correction, then rs from finish(). Objective: log of sum of squares of A and b, barrier on node distances.
usage: opt.py FILE LINE SECONDS OUT"""
from nl4 import *
def obj(f): A,b,c=f[2],f[3],f[4]; return np.log((A**2).sum()+(b**2).sum())
def correct(s,q,it=8):
    for k in range(it):
        f=ev(s,q); sc=gsc(f); e=f[0]/sc
        if np.linalg.norm(e)<1e-10: return q,J
        J=np.zeros((3,4)); st=1e-5
        for j in range(4):
            y=q.copy();y[j]+=st;z=q.copy();z[j]-=st; J[:,j]=(ev(s,y)[0]-ev(s,z)[0])/sc/(2*st)
        d=-np.linalg.pinv(J)@e
        if np.abs(d).max()>.1 or not np.all(np.isfinite(d)): return None
        q=q+d
    return None
if __name__=='__main__':
    s,q,rs=eval(open(sys.argv[1]).read().split('\n')[int(sys.argv[2])])[2:5]; q=np.array(q); rng=np.random.default_rng(1); rs,f=finish(s,q); best=obj(f); t0=time.time(); step=.02; print('start %.3f'%best,np.abs(f[2]).max())
    while time.time()-t0<float(sys.argv[3]):
        d=rng.normal(size=4)*step*(.02+np.abs(q)); 
        try:
            r=correct(s,q+d+1e-9)
            if r is None: step*=.97; continue
            x,g=finish(s,r[0]); o=obj(g)
        except (np.linalg.LinAlgError,ValueError,TypeError,IndexError): step*=.97; continue
        if o<best and abs(g[1][0])<1e-6 and mind(g[4])>2e-3: best,q,rs,f=o,r[0],x,g; step*=1.5; print('%.4f max|a| %.2f max|b| %.3f mind %.1e step %.1e'%(best,np.abs(f[2]).max(),np.abs(f[3]).max(),mind(f[4]),step),q,'rs',rs,flush=True)
        else: step*=.95
        if step<1e-6: step=.02
    open(sys.argv[4],'a').write(repr((float(np.abs(f[2]).max()),0.,list(map(float,s)),list(map(float,q)),float(rs)))+'\n'); print('c',f[4]); print('b',f[3])
