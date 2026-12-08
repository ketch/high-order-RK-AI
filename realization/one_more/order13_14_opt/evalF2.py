"""Order 14, right end F2: tableaux of the zeros found by searchF2.py, both orders of the stages 2', 3'.   evalF2.py FILE [-opt MAXA] """
import sys
from buildF2 import *
from norm import norm,line,ld
def tomat(A,b):
    s=len(b); M=np.zeros((s,s),dtype=ld)
    for i,r in enumerate(A):
        for j,v in enumerate(r): M[i,j]=ld(mp.nstr(v,25))
    return M,np.array([ld(mp.nstr(v,25)) for v in b])
def refine(Y,h,dps):
    Y=[mpf(v) for v in Y]; h=[mpf(v) for v in h]
    for d in ((dps,) if dps<=40 else (40,dps)): H.setdps(d+15); Y,r,_=L.newton(res9,Y); S=setup(Y); h,q,_=L.newton(lambda z: eqs(z,S)[0],h)
    return Y,h,S,r,q
if __name__=='__main__':
    R=[]
    for l in open(sys.argv[1]):
        w=l.split()
        if not w or w[0]!='SOL2': continue
        for o in (0,1):
            h=w[2:6]; h=[h[1],h[0]]+h[2:] if o else h
            try: Y,h,S,r,q=refine(w[6:15],h,30); t10,th,e=mixings(h,S); A,b=tomat(*tableau(Y,h,t10,th)[:2])
            except Exception as ex: print('failed',w[1],ex,flush=True); continue
            C=norm(A,b,14); s=line(A,b,14)+'  F2 %s h %s mix %.6g %.6g res %.0e'%(w[1],' '.join('%.16g'%float(v) for v in h),float(t10),float(th),float(e)); R.append((C[0],s)); print(s,flush=True)
