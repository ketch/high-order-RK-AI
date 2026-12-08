# o>3, f=eps, R order (eps,mu,nu): NM on scaled LP from U0-feasible points
from cg2 import *
from cu3 import focus
T=float(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed); tot={}; end=time.time()+T
ords=[o for o in orders if o.index(O)<o.index(Rr)]
if __name__=='__main__':
  cnt=0
  while time.time()<end:
    perm=((0,1,2),(0,2,1),(1,0,2),(1,2,0))[rng.integers(4)]; pl=list(perm); d=focus(perm,40000,rng)
    for i in range(min(len(d['s']),3)):
        o=ords[rng.integers(len(ords))]; e=d['e'][i]; g=e[0]*(1+.8*rng.random()); z0=np.r_[d['s'][i],e,g,d['beta'][i][2],d['phi'][i],g*g*.5*rng.random()]
        def f(z):
            if min(z[1:6])<=0 or z[7]<=0: return 9
            Q=b3(z[0]); return 9 if Q is None else lpG(o,Q[0][pl],Q[1][1:][pl],z[1:4],z[4],z[5],z[6],z[7])
        sim=np.vstack([z0]+[z0+np.eye(8)[k]*.06*(abs(z0[k])+.02) for k in range(8)]); z=z0
        for rep in range(4):
            R=minimize(f,z,method='Nelder-Mead',options=dict(maxfev=700,xatol=1e-8,fatol=1e-12,adaptive=True,**({'initial_simplex':sim} if rep==0 else {}))); z=R.x
            if R.fun<1e-10 or R.fun>.3: break
        cnt+=1; tot.setdefault((o,perm),[]).append((float(R.fun),z.round(5).tolist()))
  print(cnt)
  for k in sorted(tot,key=lambda k:min(tot[k])[0])[:25]: print(k,len(tot[k]),min(tot[k]),flush=True)
