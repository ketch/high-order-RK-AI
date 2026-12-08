"""Order 14: tableaux of the zeros found by search14.py (both orders of the stages 2', 3'), and optimization of c_2/c_4 and the mixings of the stages (4,5), (6,7).
eval14.py FOLDER FILE... [-opt MAXA]      FOLDER: copy of ../order14_nonlinear2.  Output: one line per method, sorted by C15."""
import sys,os
F=os.path.abspath(sys.argv[1]); files=[os.path.abspath(f) for f in sys.argv[2:] if f[0]!='-' and not f.replace('.','').replace('e','').isdigit()]; opt=float(sys.argv[sys.argv.index('-opt')+1]) if '-opt' in sys.argv else 0
from norm import norm,line,ld
import numpy as np
sys.path.insert(0,F); os.chdir(F)
from finish import refine,theta,B,mpf,mp
def tomat(A,b): 
    s=len(b); M=np.zeros((s,s),dtype=ld)
    for i,r in enumerate(A):
        for j,v in enumerate(r): M[i,j]=ld(mp.nstr(v,25))
    return M,np.array([ld(mp.nstr(v,25)) for v in b])
def move(A,b,al,t1,t2):
    """free parameters: al = c_2/c_4; stage 5 -> (1-t1) 5 + t1 4; stage 7 -> (1-t2) 7 + t2 6"""
    A=A.copy(); r=A[1,0]/(al*A[3].sum()); A[1,0]/=r; x=A[2:,1].copy(); A[2:,1]=x*r; A[2:,0]-=x*(r-1)          # a_i2 c_2 and the row sums are kept
    for p,q,t in ((4,3,t1),(6,5,t2)): A[p]=(1-t)*A[p]+t*A[q]; x=A[:,p]/(1-t); A[:,q]-=t*x; A[:,p]=x
    return A,b
def nm(f,x,h,it=250):
    n=len(x); S=[np.array(x,float)]+[np.array(x,float)+h*np.eye(n)[i] for i in range(n)]; v=[f(a) for a in S]
    for _ in range(it):
        o=np.argsort(v); S=[S[i] for i in o]; v=[v[i] for i in o]; m=np.mean(S[:-1],axis=0)
        if abs(v[-1]-v[0])<1e-5: break
        r=2*m-S[-1]; fr=f(r)
        if fr<v[0]:
            e=3*m-2*S[-1]; fe=f(e); S[-1],v[-1]=(e,fe) if fe<fr else (r,fr)
        elif fr<v[-2]: S[-1],v[-1]=r,fr
        else:
            k=(m+S[-1])/2; fk=f(k)
            if fk<v[-1]: S[-1],v[-1]=k,fk
            else: S=[S[0]]+[(S[0]+a)/2 for a in S[1:]]; v=[v[0]]+[f(a) for a in S[1:]]
    i=int(np.argmin(v)); return S[i],v[i]
def optimize(A,b,p,maxa,it=250):
    def f(x):
        if not (.02<abs(x[0])<3 and abs(1-x[1])>.02 and abs(1-x[2])>.02): return 99.
        M,_=move(A,b,*x); return float(np.log10(norm(M,b,p)[0]))+3*max(0.,float(np.log10(abs(M).max()/maxa)))
    best=min((nm(f,x0,.15,it) for x0 in ([.38,0,0],[.6,-.5,.3])),key=lambda t:t[1]); return best[0]
if __name__=='__main__':
    R=[]; seen=set()
    for fn in files:
        for l in open(fn):
            w=l.split()
            if not w or w[0]!='SOL': continue
            ix=int(w[2]); y=w[6:11]
            for o in (0,1):
                z=list(y)
                if o: z[3],z[4]=z[4],z[3]
                k=(ix,)+tuple('%.4g'%float(a) for a in z)
                if k in seen: continue
                seen.add(k)
                try: Y,s,q,r,ry,M=refine(ix,z,30); p5=[q[3],q[4],q[0],q[1],q[2]]; e,th,t25=theta(p5,s); A,b=tomat(*B.tableau(Y,p5+[th])[:2])
                except Exception as ex: print('failed',k,ex,flush=True); continue
                C=norm(A,b,14); g='ix %d y %s th %.8g theta-res %.0e'%(ix,' '.join('%.16g'%float(a) for a in q),float(th),float(e)); R.append((C[0],line(A,b,14)+'  '+g,A,b)); print(R[-1][1],flush=True)
    R.sort(key=lambda t:t[0]); print('--- sorted'); 
    for r in R:
        if abs(r[2]).max()>1e5: continue
        print(r[1])
        if opt: x=optimize(r[2],r[3],14,max(opt,0)); M,b=move(r[2],r[3],*x); print('   opt c2/c4 %.5f mix45 %.5f mix67 %.5f: '%tuple(x),line(M,b,14),flush=True)
