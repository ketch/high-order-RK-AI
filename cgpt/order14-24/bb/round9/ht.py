from interpolation import *
from pathlib import Path
import subprocess
w=Path(sys.argv[1])
def sf(f):
 a=subprocess.run([str(w/'sf')],input=str(len(f))+' '+' '.join(map(str,f)),text=True,capture_output=True,check=True).stdout
 return [tuple(z.split()) for z in a.splitlines()[:-1]]
rows=np.asarray([list(map(int,line.split())) for i in range(1,6) if (w/str(i)).exists() for line in open(w/str(i)) if len(line.split())==19],dtype=np.uint64).T.copy()
x=rows[0];print(len(x))
def times(y,v,m):
 if not m:return y
 return y*np.array([pow(int(a),m,prime) for a in v],dtype=np.uint64)%prime
def form(terms=(),name='form'):
 y=rows[13].copy()
 for i,m in terms:
    y=times(y,rows[i],m)
 for n in [len(x)-30]:
    f=fit(x,y,n//2*2)
    assert f
    H=[]
    print(terms,[len(a)-1 for a in f])
    for l,g in zip([1,-1],f):
        R=sf(g)
        print(' '.join(str(l*int(m))+':'+d+('='+s if int(d)<=2 else '') for m,d,s in R))
        H+=[' '.join([str(l*int(m)),d,s]) for m,d,s in R]
    (w/(name+'.sf')).write_text('\n'.join(H)+'\n')
import re
def take(name,n):
 r=next(a.split()[2] for a in (w/name).read_text().splitlines() if a.split()[1]==str(n))
 a=[0]*(n+1)
 for u in r.split('+'):
    j=0;b=u.split('*')[0]
    if 'k' in u:j=int(u.split('^')[1]) if '^' in u else 1
    a[j]=int(b) if b.isdigit() else 1
 y=np.zeros_like(x)
 for b in a[::-1]:y=(y*x+b)%prime
 assert np.all(y)
 return y
# forced poles and zeros
rows=list(rows)+[take('poles',4883),take('T.sf',1032),take('X.sf',282)]
def r(*v):
 a=np.zeros_like(x)
 for b in v:a=(a*x+b%prime)%prime
 return a
rows.extend([r(6,-5),r(2,-3),r(9,-23,15),r(1,-1),r(6,-15,10),r(1,-2),r(6,-17,9),take('n6.sf',423),take('n1.sf',80)])
for i,s in enumerate([[ (19,-1),(20,3),(21,24),(1,-9),(0,-j),(22,-600),(23,-1080),(24,-792),(25,-200),(26,-100),(30,-2)] for j in (5000,)]):form(s,'2f')

