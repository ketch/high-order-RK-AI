"""Principal error norm.  norm.py FILE ORDER...   C = 2-norm over the trees of order p+1 of (b.Phi-1/gamma)/sigma; E = s C^(1/p).  Compiles norm.cpp if needed."""
import sys,os,ctypes,subprocess,numpy as np
D=os.path.dirname(os.path.abspath(__file__)); so=D+'/tmp/libnorm.so'
if not os.path.exists(so): os.makedirs(D+'/tmp',exist_ok=True); subprocess.check_call(['g++','-O3','-march=native','-shared','-fPIC','-o',so,D+'/norm.cpp'])
_l=ctypes.CDLL(so); ld=np.longdouble
def norm(A,b,p):
    s=len(b); A=np.ascontiguousarray(A,dtype=ld); b=np.ascontiguousarray(b,dtype=ld); o=np.zeros(3); n=_l.norm(s,p+1,A.ctypes.data_as(ctypes.c_void_p),b.ctypes.data_as(ctypes.c_void_p),o.ctypes.data_as(ctypes.c_void_p)); return o[1],o[0],o[2],n
def load(f):
    L=[l.split() for l in open(f) if l.strip() and l[0]!='#']; s=max(int(w[1]) for w in L); A=np.zeros((s,s),dtype=ld); b=np.zeros(s,dtype=ld)
    for w in L:
        if w[0]=='a': A[int(w[1])-1,int(w[2])-1]=ld(w[3])
        if w[0]=='b': b[int(w[1])-1]=ld(w[2])
    return A,b
def line(A,b,p):
    C,e,m,n=norm(A,b,p); c=A.sum(1); s=len(b); return 's %d  C%d %.4e (max %.1e, %d trees)  max|a| %.5g  sum|b| %.4g  max|b| %.3g  nodes [%.4f,%.4f]  E %.3f  |gamma b.Phi-1| orders<=%d: %.1e'%(s,p+1,C,m,n,abs(A).max(),abs(b).sum(),abs(b).max(),c.min(),c.max(),s*C**(1/p),p,e)
if __name__=='__main__':
    for f in sys.argv[2:]: print(os.path.basename(f),line(*load(f),int(sys.argv[1])),flush=True)
