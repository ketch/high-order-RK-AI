"""As nl3.py, then solve for the mixing parameter rs, test all trees, and print methods sorted by size. usage: nl4.py SEED SECONDS OUT p q c9 a c10"""
from nl3 import *
from trees import residuals
def finish(s,q):
    """E1 = sum b t^2 is a fractional linear function of rs: fit it from three values, take the zero, repeat near the zero"""
    P=[.3,-.6,2.2]
    for _ in range(4):
        v=[ev(s,q,x)[1][0] for x in P]; M=np.array([[1,x,-e*x,-e] for x,e in zip(P,v)]); M/=np.linalg.norm(M,axis=1)[:,None]; z=np.linalg.svd(M)[2][-1]
        r=-z[0]/z[1]; f=ev(s,q,r)
        if abs(f[1][0])<1e-10: break
        d=.05*(1+abs(r)); P=[r-d,r+1.1*d,r+2.3*d]
    return r,f
if __name__=='__main__':
    s=[float(x) for x in sys.argv[4:9]]; rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); n=0;nz=0;R=[]
    while time.time()-t0<float(sys.argv[2]):
        q=[rng.uniform(-.3,1.3),rng.uniform(-.3,1.5),rng.uniform(-.3,1.5),rng.uniform(-.3,1.3)]; n+=1
        try:
            r=solve(s,q,tol=1e-11)
            if r is None or r[0]>1e-7: continue
            nz+=1; rs,f=finish(s,r[1]); A,b,c=f[2],f[3],f[4]
            if not np.isfinite(rs) or abs(f[1][0])>1e-5: continue
            T=residuals(A,b,12,np.ones(19),lambda M,x:M@x); m=max(x[2] for x in T); size=max(np.abs(A).max(),np.abs(b).max())
        except (np.linalg.LinAlgError,ValueError,TypeError,IndexError): continue
        R.append((size,m,list(map(float,r[1])),float(rs),mind(c),c.min(),c.max()))
        with open(sys.argv[3],'a') as fo: fo.write(repr((float(size),float(m),s,list(map(float,r[1])),float(rs)))+'\n')
    R.sort(); print('starts',n,'zeros of 3 eq',nz,'with trees residual<1e-6:',sum(r[1]<1e-6 for r in R))
    for r in R[:6]: print('size %.1f trees %.1e'%r[:2],'q',np.array(r[2]),'rs %.4f mind %.1e c in [%.3f,%.3f]'%r[3:])
