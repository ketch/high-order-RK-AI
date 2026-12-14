import re,sys,numpy as np
from pathlib import Path
w=Path(sys.argv[1]);p=1000003
def poly(r,n):
 a=[0]*(n+1)
 for u in r.split('+'):
    j=0;b=u.split('*')[0]
    if 'k' in u:j=int(u.split('^')[1]) if '^' in u else 1
    a[j]=int(b) if b.isdigit() else 1
 return a
def data(k):
 r={}
 path=w/(k+'.sf' if k!='poles' else k)
 for z in path.read_text().splitlines():
    if not z or z=='END':continue
    a,n,f=z.split()
    r[int(a)]=poly(f,int(n))
 return r
if __name__=='__main__':
 import ctypes as t
 lib=t.CDLL(str(w/'g.so'))
 lib.gg.argtypes=[t.c_void_p,t.c_long,t.c_void_p,t.c_long]
 def gcd(a,b):
    x,y=(np.array(v,dtype=np.uint64) for v in (a,b))
    return lib.gg(x.ctypes.data,len(x),y.ctypes.data,len(y))
 for i,a in data(sys.argv[2]).items():
    if len(a)<3:continue
    print(i,len(a)-1, ' '.join(k+str(j)+':'+str(d) for k in sys.argv[3:] for j,b in data(k).items() if (d:=gcd(a,b))))

