from interpolation import *
from pathlib import Path
import subprocess
w=Path(sys.argv[1])
def sf(f):
 a=subprocess.run([str(w/'sf')],input=str(len(f))+' '+' '.join(map(str,f)),text=True,capture_output=True,check=True).stdout
 return [tuple(z.split()) for z in a.splitlines()[:-1]]
files=[str(w/x) for x in sys.argv[2:]]
x,*V=read(files);print(len(x))
for name,y in zip('c D T W s X n1 n6 delta E3 u t h DT DX TX cX cD'.split(),V):
 if name not in ['c','D','T','X','delta','u','E3','n1','n6']:continue
 f=fit(x,y,(len(x)-20)//2*2)
 assert f, name
 H=[]
 print(name,[len(a)-1 for a in f])
 for l,g in zip([1,-1],f):
    R=sf(g)
    print(' '.join(str(l*int(m))+':'+d+('='+s if int(d)<=2 else '') for m,d,s in R))
    H+=[' '.join([str(l*int(m)),d,s]) for m,d,s in R]
 (w/(name+'.sf')).write_text('\n'.join(H)+'\n')

