"""Hensel certificate for the 4883 ordinary poles. One unramified algebra."""
from generic import *
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(m):return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def mat(a,b):return [[dot(row,col) for col in zip(*b)]for row in a]
def inv(a):
 t=a.u.inv();return Jet(t,-t*t*a.v)
def pairing(v):
 k,x,d,t,s,b,c=v
 w=t*c
 U=[0]+[c**i*evalp(g,k,x)for i,g in enumerate(F[17:23])]
 U[0]=dot(U,A)
 M=[0]+[j*(w*U[j-1]-U[j])for j in range(1,7)]
 M[0]=dot(M,A)
 K=[U[1:],M[1:]]+[[j*u[j-1] for j in range(1,7)]for u in (U,M)]
 for i in range(4):
    a=inv(K[i][i]);K[i]=[v*a for v in K[i]]
    for j in range(4):
       if j!=i:K[j]=[x-K[j][i]*y for x,y in zip(K[j],K[i])]
 Z=[[-u[j] for u in K]+[Jet(int(j==a))for a in [4,5]]for j in [4,5]]
 H=mat(Z,list(zip(*[[dot(u,G)]+[j*(j-1)*u[j-2]for j in range(2,7)] for u in (U,M)])))
 P=mat(Z,list(zip(*[[j*j*u[j-1] for j in range(1,7)]for u in (U,M)])))
 h=det(H);assert not h.u;unit(h.v)
 L=mat(P,[[H[1][1],-H[0][1]],[-H[1][0],H[0][0]]]);V=mat(L,Z)
 S=[[(j+2)*(h*Z[i][j]-(V[i][j+1] if j==4 else Jet(0)))-V[i][0]*A[j+1] for j in (4,5)]for i in range(2)]
 tr=lambda m:m[0][0]+m[1][1]
 r=tr(mat(L,S));a=tr(S)
 N=det([[(r if i==j else Jet(0))-a*L[i][j]for j in range(2)]for i in range(2)])
 assert not N.u;unit(N.v)
def check():
 h,x,d,c=map(R,json.loads(Path('main.json').read_text()))
 assert deg(h)==4883
 k=ring(h);unit(k-1)
 for v in (k,x,d,c):unit(v)
 g=[evalp(a,k,x) for a in F[:26]]
 for i in (3,22,25):unit(g[i])
 ev=lambda a:sum(x*d**i for i,x in enumerate(a))
 u=ev(g[14:17])
 t,s,b=[ev(g[i:j])/u for i,j in [(4,7),(7,10),(10,14)]]
 unit(t)
 V=[k,x,d,t,s,b,c]
 assert not any(rows('',V))
 a=[]
 for i in range(7):
    r=rows('',[Jet(v,int(i==j))for j,v in enumerate(V)])
    a.append([q.v for q in r])
 slope=[1]+solve([list(row[1:])+[-row[0]]for row in zip(*a)])
 v=[Jet(x,y)for x,y in zip(V,slope)]
 assert all(not r.v for r in rows('',v))
 pairing(v)
 print('4883 distinct simple pairing zeros, numerator order 1, pole degree',4883*3)
if __name__=='__main__':check()

