from high import *
def verify(name):
 tag=name[:-1];inf=name[-1]=='i'
 h,*v=map(R,centres[name])
 y=ring(h)
 assert not v[0]-y
 Y,d,t,s,b,c=v
 for a in (t,c):unit(a)
 if inf:assert not d
 else:unit(d)
 e,u,n=weights(tag)
 z=[leading(a,tag,y,e if i<4 else u if i<17 else n) for i,a in enumerate(F[:23])]
 unit(z[-1])
 if tag in ['kx','xx']:
   unit(leading(F[3],tag,y,e+1));unit(z[2])
   unit(y)
 else:unit(z[3])
 unit(z[16] if inf else evpoly(z[14:17],d))
 if tag in ('ki','xx'):unit(y)
 if tag=='xx':unit(y-1)
 unit(leading(F[25],tag,y,{'ki':-1,'xx':-3,'kx':-3,'a':0,'one':0}.get(tag,1)))
 # Original six equations, parameter omitted.
 M=[]
 for i in range(6):
    V=[Jet(r,int(i==j)) for j,r in enumerate(v)]
    N=[0]+[leading(a,tag,V[0],n) for a in F[17:23]]
    res=rows('di' if inf else 'plain',[0]+V,N)
    assert not any(t.u for t in res)
    M.append([t.v for t in res])
 solve([list(x)+[0] for x in zip(*M)])
 print(name,deg(h),'simple',e,u,n)
