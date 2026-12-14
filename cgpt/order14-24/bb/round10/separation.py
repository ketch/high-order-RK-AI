from generic import *
from profiles import value
from itertools import combinations
B=json.loads(Path('../round7/boundary.json').read_text())
for v in B['zero']+[B['third']]:
 h=R(v['h']);t=ring(h);k=R(v['k']) if 'k'in v else t
 unit(evalp(F[25],k,R(v['x'])))
fixed={
 '0':[0,1],'1':[-1,1],'2':[-2,1],'g':[-5,3],'b':[-3,2],'a':[-5,6],
 'p35':[-6,-7,6],'p45':[-13,-11,-23,22],'p46':[-17,-17,18],
 'r':[15,-23,9],'q':[10,-15,6],'j':[-3,25,-39,18],
 'v':[300,-700,627,-254,40],'z':[3850,-18325,27814,-17583,4050],
 's11':[1,1,-9,6],'s7':[-1,7,-7,10],'s9':[1,-3,-9,6],
 'old6':[1,-6,-9,66,585,-918,360]}
for tag in ['ct','cn']:
 it=iter(map(int,Path(tag+'.dat').read_text().split()))
 fixed[tag]=[next(it)for i in range(2*next(it))][::2]
 assert all(int(u)==1 for u in Path(tag+'.dat').read_text().splitlines()[0].split()[2::2])
for tag in ['ed','uc','ns','di','ti','dz','tz','xxi','xxf']:fixed[tag]=centres[tag][0]
for i in range(2):fixed['old'+str(i)]=B['zero'][i]['h']
for tag in ['s7','s9','s11']:
 k=ring(R(fixed[tag]));unit(evalp(F[25],k,1-k))
fixed['main']=json.loads(Path('main.json').read_text())[0]
for i,g in fixed.items():
 assert deg(R(g))==len(g)-1
 ring(R(g))
for i,j in combinations(fixed,2):
 z=gcd(R(fixed[i]),R(fixed[j]))
 assert deg(z)==0,(i,j,deg(z))
for a,b in [('kxi','kxf'),('xxi','xxf')]:
 assert deg(gcd(R(centres[a][0]),R(centres[b][0])))==0
for a in ('kxi','kxf'):
 unit(2*ring(R(centres[a][0]))-3)
for a in ('kif',):
 unit(ring(R(centres[a][0]))-1)
print('finite projections and scale-zero guards',len(fixed))

k=ring(R(fixed['s11']))
v=[k,1-k,ar.elt(Q(1,2)),ar.elt(Q(1,2)),ar.elt(11),ar.elt(-24),ar.elt(0)]
for name in ('ed','uc','ns'):unit(boundary(name,v))
