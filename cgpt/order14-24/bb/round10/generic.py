"""Verify transverse centres of the six scalar equations over a finite etale algebra."""
from al import *
w=Path(sys.argv[1]);centres=json.loads(Path('centres.json').read_text());F=inp(sys.argv[2])
A=[0,54,-675,3300,-7425,7722,-3003]
G=[0,1566,-26550,148500,-362340,398970,-162162]
def rows(tag,v,n=None): # variables k X d t s b c
 k,x,d,t,s,b,c=v
 y=0*d+1
 di=tag=='di';ti=tag=='ti'
 I=d if di else y;D=y if di else d
 J=t if ti else y;T=y if ti else t
 if n is None:n=[0]+[evalp(a,k,x) for a in F[17:23]]
 n[0]=sum(A[j]*c**j*n[j] for j in range(1,7))
 m=(s-2*J)*n[0]+sum((-j*J*A[j]+c*T*G[j])*c**j*n[j] for j in range(1,7))
 r=[D*m-2*I*T*n[0]+(6*I*J-2*I*s-b)*n[1]]
 for j in range(2,7):
    r.append(j*(j-1)*D*T*n[j-2]+j*(D*s-(j+1)*(D*J+I*T))*n[j-1]+((j+1)*I*((j+2)*J-s)-b)*n[j])
 return r
def boundary(tag,v):
 k,x,d,t,s,b,c=v
 if tag in ['di','dz']:return d
 if tag in ['ti','tz','ct','cn']:return t
 if tag=='ed':return evalp(F[3],k,x)
 if tag=='ns':return evalp(F[22],k,x)
 if tag=='uc':return sum(evalp(F[14+i],k,x)*d**i for i in range(3))
 if tag=='pure':return evalp(F[25],k,x)
 raise ValueError(tag)
class Jet:
 def __init__(self,u,v=0):self.u=ar.elt(u);self.v=ar.elt(v)
 def __add__(a,b):return Jet(a.u+b.u,a.v+b.v) if isinstance(b,Jet) else Jet(a.u+b,a.v)
 __radd__=__add__
 def __neg__(a):return Jet(-a.u,-a.v)
 def __sub__(a,b):return a+(-b)
 def __rsub__(a,b):return b+(-a)
 def __mul__(a,b):return Jet(a.u*b.u,a.v*b.u+a.u*b.v) if isinstance(b,Jet) else Jet(a.u*b,a.v*b)
 __rmul__=__mul__
 def __pow__(a,i):
    if i==0:return Jet(1)
    return Jet(a.u**i,i*a.v*a.u**(i-1))
def solve(M):
 n=len(M)
 for j in range(n):
    i=next(i for i in range(j,n) if M[i][j])
    M[i],M[j]=M[j],M[i]
    u=ar.elt(M[j][j]).inv();M[j]=[u*z for z in M[j]]
    for i in range(n):
       if i!=j:M[i]=[a-M[i][j]*b for a,b in zip(M[i],M[j])]
 return [r[-1] for r in M]
def linear(tag,v,indices,ids):
 out=[]
 for j in indices:
    V=[Jet(t,int(i==j)) for i,t in enumerate(v)]
    R=rows(tag,V)+[boundary(tag,V)]
    out.append([R[i].v for i in ids])
 return solve([list(col)+[int(j==len(ids)-1)] for j,col in enumerate(zip(*out))])
def point(tag,h,V):
 k=ring(h)
 assert not k-V[0]
 v=[ar.reduced(t) for t in V]
 if tag=='di':
    v.insert(2,ar.elt(0));v.insert(5,ar.elt(0))
    v[5]=rows(tag,v)[2]/evalp(F[19],*v[:2])
 if tag=='ti':
    v[3:3]=[ar.elt(0)]*3
    table=[]
    for i in [3,4]:
       r=rows(tag,v)[i]
       m=[]
       for j in [4,5]:
          a=v[:];a[j]=ar.elt(1);m.append(rows(tag,a)[i]-r)
       table.append(m+[-r])
    v[4:6]=solve(table)
 if tag in ['dz','tz','ct','cn']:
    v.insert(2 if tag=='dz' else 3,ar.elt(0))
    v.append(ar.elt(0))
 k,x,d,t,s,b,c=v
 unit(k-1)
 zero=tag in ['dz','tz','ct','cn']
 assert not any(rows(tag,v)[int(zero):]) and not boundary(tag,v),tag
 for i in [0,1,2,3,6]:
    if i==6 and zero or i==2 and tag in ['di','dz'] or i==3 and tag in ['ti','tz','ct','cn']:continue
    unit(v[i])
 if zero:
    linear(tag,v,list(range(6)),list(range(1,7)))
    n=[0]+[evalp(f,k,x) for f in F[17:23]]
    row=[(6-2*s-b)*n[1]]+[((s-2-j)*d-2*t)*A[j]*n[j] for j in range(1,7)]
    row=trim(row)
    unit(row[-1]);unit(row[0])
    assert len(ar.gcd(row,[i*y for i,y in enumerate(row)][1:]))==1
    assert len(row)==7
    for i in (3,22,25):unit(evalp(F[i],k,x))
    unit(boundary('uc',v))
    print(tag,'centres',deg(h),'finite scales',len(row)-1)
    return
 g=linear(tag,v,list(range(7)),list(range(7)))
 unit(g[0])
 if tag!='ed' and tag!='di':unit(evalp(F[3],k,x))
 if tag!='ns':unit(evalp(F[22],k,x))
 if tag not in ('uc','di','ti'):unit(boundary('uc',v))
 for i in (23,24,25):unit(evalp(F[i],k,x))
 print(tag,'transverse',deg(h),'k etale')
