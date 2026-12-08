"""Random walk in the 6-dimensional family of zeros: keep nodes in a moderate range and apart. usage: improve.py IN OUT SEED SECONDS"""
import sys,ast,re,time
from half import *
from scipy.optimize import least_squares
rng=np.random.default_rng(int(sys.argv[3])); T0=time.time(); tmax=float(sys.argv[4])
sols=[ast.literal_eval(re.sub(r'np\.float64\(([^)]*)\)',r'\1',l)) for l in open(sys.argv[1]) if l.strip()]
def score(p,br):
    i1={};i2={}; half(*p[:7],br=br[0],info=i1); half(*p[7:],br=br[1],info=i2)
    x=np.array([0]+i1['nodes']); y=np.array([0]+i2['nodes']); k=np.array(i1['ka']+i2['ka']); tot=0.
    for v in (x,y):
        tot+=np.sum(np.maximum(0,abs(v-.5)-.5)**2)*20
        g=abs(v[:,None]-v[None])[np.triu_indices(len(v),1)]; tot+=np.sum(.0025/(g**2+1e-9))
    g=abs(x[:,None]-(1-y)[None]).ravel(); tot+=np.sum(.0005/(g**2+1e-9))
    return tot+5*np.sum(k**2)+.02*(p[0]**2+p[7]**2),i1,i2
out=open(sys.argv[2],'a')
for n,s in enumerate(sols):
    p=np.array(s['p']); br=s['br']; f=lambda q:residual(q,br); best,_,_=score(p,br); st=.05; t1=time.time(); acc=0
    while time.time()-t1<tmax/len(sols):
        try:
            h=1e-6; J_=np.array([(f(p+h*e)-f(p-h*e))/2/h for e in np.eye(14)]).T; Z=np.linalg.svd(J_)[2][8:].T
            g=np.array([(score(p+h*z,br)[0]-score(p-h*z,br)[0])/2/h for z in Z.T]); ok=False
            for tr in range(6):
                d=Z@(-g/np.linalg.norm(g)+.5*rng.normal(size=6)*(tr>0))*st
                q=p+d
                try:
                    for it in range(4): q=q-np.linalg.pinv(J_,rcond=1e-5)@f(q)
                    if np.linalg.norm(f(q))>1e-6: raise Bad
                    v=score(q,br)[0]
                except (Bad,np.linalg.LinAlgError): st*=.6; continue
                if v<best: p,best,ok=q,v,True; st*=1.5; acc+=1; break
                st*=.6
            if not ok and st<1e-7: break
        except (Bad,np.linalg.LinAlgError): break
    r=least_squares(f,p,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15) if acc else None; p=r.x if r is not None else p
    v,i1,i2=score(p,br); nr=float(np.linalg.norm(f(p)))
    out.write(repr(dict(p=p.tolist(),br=br,res=nr,score=float(v),nodes=[[float(x) for x in i['nodes']] for i in (i1,i2)],ka=[[float(x) for x in i['ka']] for i in (i1,i2)]))+'\n'); out.flush()
    print(n,'score %.2f'%v,'res %.0e'%nr,'steps',acc,np.round(i1['nodes'],3),np.round(i2['nodes'],3),'ka',np.round(i1['ka'],3),np.round(i2['ka'],3),flush=True)
