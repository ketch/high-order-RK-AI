"""Newton polygons, exact formal branches and clipped Sylvester orders at w=0."""
from fractions import Fraction as F
from math import comb,gcd,prod
from functools import reduce
from pathlib import Path
import os,sys,pickle,re,subprocess
import sympy as sp

x=sp.Symbol('x')
# Working jet lengths only. The computed lower bounds are collected independently.
PRECISIONS=[1,1,1,1,9,3,12,8,8,11,10,22,14,12,11,13,34,22,61]

def shift(P,r):
 n=len(P);v=F(r);powers=[v.numerator**i*v.denominator**(n-1-i) for i in range(n)]
 return [[sum(comb(j,i)*powers[j-i]*P[j][k] for j in range(i,n)) for k in range(len(P[0]))] for i in range(n)]
def factors(C):
 return sp.factor_list(sp.Poly.from_list(C[::-1],x,domain=sp.QQ))[1]
def newton(P,m,e,path,leaves):
 d=len(P[0]);v=[next((j for j,a in enumerate(row) if a),d) for row in P]
 hull=[]
 for i in range(m+1):
  if v[i]==d:continue
  while len(hull)>=2:
   j,k=hull[-2:]
   if (v[k]-v[j])*(i-k)<(v[i]-v[k])*(k-j):break
   hull.pop()
  hull.append(i)
 for j,k in zip(hull,hull[1:]):
  slope=F(v[j]-v[k],k-j);l=slope.numerator;h=slope.denominator
  assert l>0
  depth=v[j]*h+j*l
  C=[P[i][(depth-i*l)//h] if (depth-i*l)%h==0 and 0<=(depth-i*l)//h<d else 0 for i in range(j,k+1)]
  for fac,n in factors(C):
   u=tuple(map(int,fac.clear_denoms(convert=True)[1].primitive()[1].all_coeffs()[::-1]))
   record=path+[(l,h,u,n)]
   if n==1:
    leaves.append(record);continue
   assert len(u)==2
   d2=min(120,(d-1)*h-depth+1)
   Q=[[row[(z+depth-i*l)//h] if (z+depth-i*l)%h==0 and 0<=(z+depth-i*l)//h<len(row) else 0 for z in range(d2)] for i,row in enumerate(P)]
   newton(shift(Q,F(-u[0],u[1])),n,e*h,record,leaves)

def tree(work):
    H,arrays=pickle.load((work/'cover.pkl').open('rb'));P=arrays[0]
    leaves=[]
    for g,m in factors([row[0] for row in P]):
        u=tuple(map(int,g.clear_denoms(convert=True)[1].primitive()[1].all_coeffs()[::-1]))
        if m==1:leaves.append([(0,1,u,1)]);continue
        assert len(u)==2
        newton(shift(P,F(-u[0],u[1])),m,1,[(0,1,u,m)],leaves)
    assert len(leaves)==19 and sum(len(path[-1][2])-1 for path in leaves)==40
    with (work/'places.pkl').open('wb') as fp:pickle.dump(leaves,fp)
    for i,path in enumerate(leaves):
        print('[X] place',i,'successive (slope numerator, denominator, edge factor in ascending powers, multiplicity)',path)
    print('[X] 40 geometric sheets have simple final edge roots')

def transf(A,path,K,dmax=40):
 # common rational scaling at each translation in Y up to degree dmax.
 # Rational shifts are applied as leading coefficients; the last coefficient is left free.
 A=A+[[0]*len(A[0]) for j in range(dmax+1-len(A))]
 e=1;k=0
 for l,h,u,m in path[:-1]:
  if l or h!=1:
   A=[[row[(v-i*l)//h] if v>=i*l and (v-i*l)%h==0 and (v-i*l)//h<len(row) else 0 for v in range(K)] for i,row in enumerate(A)]
  A=shift(A,F(-u[0],u[1]))
  e*=h;k=k*h+l
 l,h,u,m=path[-1];e*=h;k=k*h+l
 A=[[row[(v-i*l)//h] if v>=i*l and (v-i*l)%h==0 and (v-i*l)//h<len(row) else 0 for v in range(K)] for i,row in enumerate(A)]
 return A,e,k
def generate(arrays,H,path,fn,K):
 der=[[j*u for u in row] for j,row in enumerate(arrays[0]) if j]
 arrays=[arrays[0],der]+arrays[1:]
 with open(fn,'w') as out:
  print(len(path[-1][2])-1,*path[-1][2],file=out)
  e=prod(v[1] for v in path)
  print(K,e,file=out)
  # Norm of h(g), already a unit at this endpoint.
  hg=[H[j//e] if not j%e and j//e<len(H) else 0 for j in range(K)]
  print(len(hg),*hg,file=out)
  for i,A in enumerate(arrays):
   B,e,k=transf(A,path,K)
   first=next(j for j in range(K) if any(r[j] for r in B))
   if i==0:
    scale=first
   if i==1: div=first
   v=scale if i==0 else div
   assert first>=v,(i,first,v)
   rows=[r[v:] for r in B]
   while rows and not any(rows[-1]):rows.pop()
   content=reduce(gcd,(a for r in rows for a in r),0) if i==0 else 1
   print(len(rows),v,file=out)
   for row in rows:
    while row and not row[-1]:row.pop()
    print(len(row),*(v//content for v in row),file=out)
 return scale,div

def leaf(work,i):
    H,A=pickle.load((work/'cover.pkl').open('rb'))
    path=pickle.load((work/'places.pkl').open('rb'))[i]
    precision=PRECISIONS[i]
    file=work/'local-system'
    generate(A,H,path,file,precision+100)
    result=subprocess.check_output([os.environ['ENDPOINT_ORDERS'],str(file),str(precision)],text=True).strip()
    file.unlink()
    q,l,r=map(int,re.findall(r'[QI]>=(\d+)',result))
    d=len(path[-1][2])-1;e=prod(v[1] for v in path)
    a,b=F(d,e)*min(q,r),F(d,e)*min(l,r)
    (work/('order-%02d'%i)).write_text('%s %s'%(a,b))
    print('[X] leaf',i,'e,d,N',e,d,precision,result,'mixed and regular contributions',a,b)
def total(work):
    rows=[list(map(F,(work/('order-%02d'%i)).read_text().split())) for i in range(19)]
    counts=[sum(col) for col in zip(*rows)]
    assert counts==[240,833]
    print('[P,X] endpoint orders of the same-point norms for indeterminate z: mixed >=240, regular >=833; reflection supplies the other regular endpoint')

if __name__=='__main__':
    mode=sys.argv[1];work=Path(sys.argv[2])
    if mode=='tree':tree(work)
    elif mode=='leaf':leaf(work,int(sys.argv[3]))
    elif mode=='total':total(work)
    else:raise ValueError(mode)
