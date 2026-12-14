import os,sys,ctypes as ct,numpy as np,json
lib=ct.CDLL(os.environ['ROUND5_INTERP']);P=ct.c_void_p;I=ct.c_long
lib.interpolate.argtypes=[P,P,I,I,P,P];lib.check.argtypes=[P,P,I,P,I,P,I,I];lib.check.restype=ct.c_int
lib.factor.argtypes=[P,I,I,P]
prime=int(os.getenv('P',1000003))
def read(files):return np.array([list(map(int,line.split())) for file in files for line in open(file) if line[0].isdigit()],dtype=np.uint64).T.copy()
def fit(x,y,n):
 f=np.zeros(n,dtype=np.uint64);g=f.copy();lib.interpolate(x.ctypes.data,y.ctypes.data,n,prime,f.ctypes.data,g.ctypes.data)
 f=np.trim_zeros(f,'b');g=np.trim_zeros(g,'b')
 if lib.check(x.ctypes.data,y.ctypes.data,len(y),f.ctypes.data,len(f),g.ctypes.data,len(g),prime):
  return list(map(int,f)),list(map(int,g))
def factors(row,modulus=None):
 f=np.array(row,dtype=np.uint64);res=np.zeros(5*len(f)+3,dtype=np.uint64);lib.factor(f.ctypes.data,len(f),prime if modulus is None else modulus,res.ctypes.data)
 j=1;out=[]
 for i in range(int(res[0])):
  m,d=map(int,res[j:j+2]);out.append((list(map(int,res[j+2:j+2+d])),m));j+=d+2
 return out
