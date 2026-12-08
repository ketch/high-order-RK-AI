"""Newton's method for t_20 = sum b t^2 = sum b c t^2 = 0 on the family of linear zeros (3 parameters) times the two free reflected
diagonal entries. Nodes of each half and of the two halves are kept apart. usage: DPS=40 python3 solve_nl.py ZEROFILES(comma) SEED SECONDS OUT"""
import sys,time,ast
import numpy as np, nl, leftW as LW
from nl import mpf
from scipy.optimize import least_squares
SEP=1e-3
def info(z,br):
    i1={};i2={}; LW.leftW(*z[:4],br=br[0],info=i1); LW.half(*z[4:11],br=br[1],info=i2); return i1,i2
def G(z,br,full=False):
    i1,i2=info(z,br); q=[mpf(float(x)) for x in z]
    L=nl.leftW(*q[:4],near=i1['nodes'][4:6]); nr=i2['nodes']; A2,C2=nl.build_half(q[4:11],(nr[1],nr[4],nr[5]),q[11],q[12])
    R=nl.tree_eqs(L,A2,C2); c=[float(x) for x in R['c']]+[float(L['c6'])]
    cc=c[1:6]+[c[16]]; dd=[float(1-x) for x in C2]; al=[0.]+cc+dd; R['sep']=min(abs(al[i]-al[j]) for i in range(len(al)) for j in range(i)); R['maxc']=max(abs(x) for x in al)
    g=np.array([float(R['t'][6]),float(R['S'][0]),float(R['S'][1])]); return (g,R) if full else g
def lin(z,br): return LW.resW(z[:11],br)
def retract(z,br,Ji):
    for it in range(12):
        r=lin(z,br); n=np.linalg.norm(r)
        if n<2e-12: return z
        if n>.3: raise LW.Bad
        z=z.copy(); z[:11]-=Ji@r
    if n<1e-10: return z
    raise LW.Bad
def jac(z,br):
    h=1e-6; J=np.array([(lin(z+h*e,br)-lin(z-h*e,br))/2/h for e in np.eye(13)[:11]]).T; u,s,v=np.linalg.svd(J,full_matrices=False)
    Ji=v[:8].T@((u[:,:8]/s[:8]).T); Z=np.zeros((13,5)); Z[:11,:3]=v[8:].T; Z[11,3]=Z[12,4]=1; return Ji,Z,s
ERR=(LW.Bad,np.linalg.LinAlgError,AssertionError,ZeroDivisionError,ValueError,IndexError)
def newton(z,br,maxit=40,verbose=False):
    g=G(z,br); 
    for it in range(maxit):
        Ji,Z,s=jac(z,br); h=1e-5
        D=np.array([(G(retract(z+h*w,br,Ji),br)-G(retract(z-h*w,br,Ji),br))/2/h for w in Z.T]).T
        # scale: relative size of variables
        d=Z@np.linalg.pinv(D,rcond=1e-10)@(-g); m=np.linalg.norm(d); st=min(1.,.15/m); ok=False
        for k in range(9):
            try:
                y=retract(z+st*d,br,Ji); gg,R=G(y,br,True)
                if np.linalg.norm(gg)<np.linalg.norm(g)*(1-.1*st) and R['sep']>SEP and R['maxc']<4: ok=True; break
            except ERR: pass
            st*=.4
        if verbose: print(it,g,st,ok,flush=True)
        if not ok: return z,g,it
        z,g=y,gg
        if np.linalg.norm(g)<1e-9: return z,g,it
    return z,g,it
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[2])); T0=time.time(); tmax=float(sys.argv[3]); out=open(sys.argv[4],'a'); n=0; bad=0; rs=[]
    while time.time()-T0<tmax:
        sols=[ast.literal_eval(l) for f in sys.argv[1].split(',') for l in open(f) if l.strip()]
        sols=[s for s in sols if min(s['sep'])>SEP and s['sv'][7]>1e-4 and max(abs(x) for v in s['nodes'] for x in v)<3]
        s=sols[rng.integers(len(sols))]; br=s['br']; z=np.concatenate([s['q'],rng.normal(0,.3,2)])
        try:
            Ji,Z,_=jac(z,br)
            for k in range(rng.integers(6)):      # random walk in the family
                try: y=retract(z+Z@rng.normal(0,.04,5),br,Ji); g,R=G(y,br,True)
                except ERR: continue
                if R['sep']>SEP and R['maxc']<3: z=y; Ji,Z,_=jac(z,br)
            if G(z,br,True)[1]['sep']<SEP: bad+=1; continue
            z,g,it=newton(z,br)
        except ERR: bad+=1; continue
        n+=1; r=np.linalg.norm(g); rs.append(r); 
        try: R=G(z,br,True)[1]
        except ERR: continue
        print(n,bad,'it',it,'|g| %.1e'%r,'sep %.1e'%R['sep'],'maxb %.1e'%max(abs(float(x)) for x in R['b']),'maxc %.2f'%R['maxc'],'zeros',len(sols),flush=True)
        if r<1e-6: out.write(repr(dict(z=z.tolist(),br=br,g=g.tolist(),sep=R['sep'],b=[float(x) for x in R['b']],c=[float(x) for x in R['c']],t=[float(x) for x in R['t']]))+'\n'); out.flush()
    print('runs',n,'bad',bad,'best',np.sort(rs)[:10])
