import sys; sys.argv=['x','1','1','/dev/null']
from efast import *
np.set_printoptions(linewidth=230,precision=5,suppress=True); rng=np.random.default_rng(1); t0=time.time(); LIM.update(sep=1e-3,bmax=400.,bmin=1e-8,lo=-4,hi=5)
for L,C in Lwalk(rng,10):
    if time.time()-t0>40: break
    try: z,k,b=ez(L,C,rng,60,15)
    except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
    if z: break
print(repr(z),C); y=z[0]; LIM.update(sep=1e-4,bmax=3000.,bmin=1e-13,lo=-8,hi=8); I=[]; s=lm2(y,C,it=1500,info=I); print(I,s[0],repr(list(s[1])),s[2],s[3][0].real,'\n c',s[3][2],'\n b',s[3][3])
