"""Random descent in the two-parameter family of zeros of all 11 equations: moderate t, b, nodes; nodes apart.
usage: DPS=40 python3 improve_nl.py ZEROS(comma) OUT SEED SECONDS"""
import sys,time,ast
from solve_nl import *
def score(R):
    b=np.array([abs(float(x)) for x in R['b']]); t=np.array([abs(float(x)) for x in R['t']])
    return np.log10(1+t.max())*2+np.log10(1+b.max())+.5*np.log10(1/R['sep'])+3*max(0,R['maxc']-1)+.1*np.log10(1/b.min())
rng=np.random.default_rng(int(sys.argv[3])); T0=time.time(); sols=[ast.literal_eval(l) for f in sys.argv[1].split(',') for l in open(f) if l.strip()]
out=open(sys.argv[2],'a')
def tang(z,br):
    Ji,Z,_=jac(z,br); h=1e-5
    D=np.array([(G(retract(z+h*w,br,Ji),br)-G(retract(z-h*w,br,Ji),br))/2/h for w in Z.T]).T
    u,s,v=np.linalg.svd(D); return Ji,Z,D,Z@v[3:].T
def correct(z,br,Ji,Z,D):
    z=retract(z,br,Ji); g=G(z,br)
    for it in range(8):
        if np.linalg.norm(g)<1e-9: return z
        z=retract(z-Z@np.linalg.pinv(D,rcond=1e-10)@g,br,Ji); g0=g; g=G(z,br)
        if np.linalg.norm(g)>2*np.linalg.norm(g0): break
    if np.linalg.norm(g)<1e-8: return z
    raise LW.Bad
for n,s in enumerate(sols):
    z=np.array(s['z']); br=s['br']; t1=time.time(); st=.02; acc=0
    try: best=score(G(z,br,True)[1]); Ji,Z,D,N_=tang(z,br)
    except ERR: continue
    b0=best; d0=None
    while time.time()-t1<float(sys.argv[4])/len(sols) and st>1e-6:
        d=N_@rng.normal(size=N_.shape[1]) if d0 is None else N_@(N_.T@d0); d/=np.linalg.norm(d); ok=False
        for sg in (1,-1):
            try: y=correct(z+sg*st*d,br,Ji,Z,D); R=G(y,br,True)[1]; v=score(R)
            except ERR: continue
            if v<best and R['sep']>5e-4:
                d0=sg*d; z,best,ok=y,v,True; st*=1.4; acc+=1
                try: Ji,Z,D,N_=tang(z,br)
                except ERR: ok=False
                break
        if not ok: st*=.75 if d0 is None else 1.; d0=None
    g,R=G(z,br,True); out.write(repr(dict(z=z.tolist(),br=br,g=g.tolist(),sep=R['sep'],score=float(best),b=[float(x) for x in R['b']],c=[float(x) for x in R['c']],t=[float(x) for x in R['t']]))+'\n'); out.flush()
    print(n,'score %.2f -> %.2f'%(b0,best),'steps',acc,'|g| %.0e'%np.linalg.norm(g),'sep %.1e'%R['sep'],'max t %.1e'%max(abs(float(x)) for x in R['t']),'max b %.1e'%max(abs(float(x)) for x in R['b']),'maxc %.2f'%R['maxc'],flush=True)
