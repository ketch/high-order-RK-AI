"""Construct and enclose the 35-stage tableau and check the support and rank hypotheses."""
from products17 import *
from join21 import lin,pivots
from rank16 import rank_at_least,defects
from types import SimpleNamespace
from iv import P as precision
def half(v,pre,P,t):
    nod=pre[3];xi,z1,w1=v[1:4];d=v[0]/xi
    k,a,Q,Pb,ph,cu,ka,psi=opening(v,True)
    z=iv(0);o=iv(1);al=o/3
    A=[[],[al],[o/2-o/(8*al),o/(8*al)],[-o+o/(2*al),-o/(2*al),2*o],[o/6,z,2*o/3,o/6]]
    c=[z,al,o/2,o,o]
    E=lambda x:b.pw(x,9)
    R=[(99,E(z),[o]),(4,E(o),[z,z,z,z,o]),(3,[o/(i+1) for i in range(10)],A[-1])]
    def stage(j,x,f,omit=None):
        rs=[(h,r) for m,h,r in R if m>=j-1]
        mat=list(zip(*[h[:j] for h,r in rs]))
        def row(target,om=False):
            mm=mat[:]
            if om:mm.append([r[omit] if omit<len(r) else z for h,r in rs]);target=target+[z]
            w=lin(mm,target)
            return [sum((s*r[i] for s,(_,r) in zip(w,rs) if i<len(r)),z) for i in range(len(c))]
        g=row([f[i+1]/(i+1) for i in range(j)])
        sig=row([f[i+1]-x*f[i] for i in range(j)],omit is not None)
        m=[z if i==omit else s/(x-c[i]) for i,s in enumerate(sig)]
        sc=f[0]+sum(m,z);assert not sc.has0()
        new=[(g[i]+sum(m[l]*A[l][i] for l in range(i+1,len(c))))/sc for i in range(len(c))]
        A.append(new);c.append(x);R.append((j,f,[-s for s in m]+[sc]))
    stage(4,k,[z,1/k,2*o,3*o,4*o])
    stage(5,k,add([E(k),E(o)],[1,-a]),5)
    uu=b.prod(b.lin(k),[z,-o,o],[-o,2*o]);ix=[s*xi/(i+1) for i,s in enumerate(E(xi))]
    stage(5,apply(ix,shift(uu))/apply(ix,uu),ix)
    stage(6,xi,E(xi),7)
    G=[b.dif(b.mul(Q,p)) for p in [Pb,ph]]
    def ff(laws,free):
        mat=[[(p[i] if i<len(p) else z) for i in range(1,7)] for p in laws]+[basis(6)[j-1] for j,val in free]
        return [z]+square(mat,[z]*len(laws)+[val for j,val in free])
    stage(6,z1,ff(list(map(J,G))+[b.mul(b.lin(z1),p) for p in G],[(1,o),(6,z)]))
    stage(6,w1,ff([psi,b.dif(b.mul(psi,b.lin(w1))),add([b.dif(b.mul(Q,cu)),b.dif(psi)],[1,ka])],[(1,o),(2,z),(6,z)]))
    for j in range(1,4):stage(7,nod[j]/d,add([E(nod[j]/d),E(xi)],[1,-t[j]]),10 if j==1 else None)
    for j in range(4,8):stage(8,nod[j]/d,add([E(nod[j]/d)]+[E(x/d) for x in nod[:4]],[1]+[-y for y in P[j]]))
    col=[r[1] if len(r)>1 else z for r in A]
    rr=[r for j,f,r in R if j==6][1:3]
    ps=[(3,4),(5,6)]
    th=square([[r[j]*(col[i]-col[j])*(col[i]-col[j]) for i,j in ps] for r in rr],[apply(r,[x*x for x in col]) for r in rr])
    A=[r+[z]*(18-len(r)) for r in A]
    for (i,j),s in zip(ps,th):
        A[j]=add([A[i],A[j]],[s,1-s])
        for r in A:r[i]-=s*r[j]/(1-s);r[j]/=1-s
    for i in range(18):
        for j in range(i,18):assert A[i][j].has0();A[i][j]=z
    H=SimpleNamespace(A=A,c=c)
    rank_at_least(defects(H,6),7);rank_at_least(defects(H,7),10);rank_at_least(defects(H,8),13)
    rank_at_least([f[:8] for j,f,r in R if j>=7],8)
    return [[d*t for t in r] for r in A]
def construct(name):
    de,v,h=certify17(name);pre,P,t,Tp=prepare17(v,de)
    f=lambda w:eq(w,pre,P,t,Tp,de)
    ok,box=krawczyk(f,h,iv('1e-69').mag());assert ok=='PASSED'
    eq(box,pre,P,t,Tp,de,True)
    left=half(v,pre,P,t);H=trees16.right_for_products(pre,box,True)
    rank_at_least(defects(H,7),9)
    c=v[-3];nod=pre[3]
    rs=[(f,r) for j,r,f in H.rows if j>=7]
    rows=solve([[a*s for a,s in zip(f[:8],b.pw(c,7))] for f,r in rs],[r for f,r in rs])
    y=[1-c*x for x in H.c[::-1]];cols=list(zip(*rows))[::-1]
    m=[[apply(col,[pair(q,p) for q in basis(8)]) for p in basis(10)] for col in cols]
    nd=[iv(0)]+nod;active=[0,8]+list(range(11,18));vv=list(zip(*[b.pw(n,8) for n in nd]))
    # The polynomial attached to the dead anchor is a multiple of the live nodal polynomial.
    rho=list(zip(*solve(vv,[[m[i][k+1]-y[i]*m[i][k] for i in range(17)] for k in range(9)])))
    rho=[[x/(n-y[i]) for x,n in zip(r,nd)] for i,r in enumerate(rho)]
    eta=[v0[0]-sum(r) for v0,r in zip(m,rho)]
    weights=square(vv,[iv(F(1,k+1))-sum(r[k] for r in m) for k in range(9)])
    weights=[x+sum(col) for x,col in zip(weights,zip(*rho))]
    zeros=[iv(0)]*18
    def expand(r):
        out=zeros[:]
        for i,x in zip(active,r):out[i]=x
        return out
    w=expand(weights)+eta
    block=[[c*H.A[16-j][16-i] for j in range(i)] for i in range(17)]
    lam=list(zip(*solve(vv,[[m[i][k+1]/(k+1)-sum(a*r[k] for a,r in zip(block[i],m)) for i in range(17)] for k in range(9)])))
    rho=list(map(expand,rho));A=left[:]
    for i in range(17):
        row=expand(lam[i])
        row=[(v+sum(a*r[j] for a,r in zip(block[i],rho))-sum(x*r[j] for x,r in zip(rho[i],left)))/eta[i] for j,v in enumerate(row)]
        A.append(row+[a*e/eta[i] for a,e in zip(block[i],eta)])
    ref=(src17/('s35_p17_realization_'+name+'.txt')).read_text().splitlines()
    largest=F(0)
    for l in ref:
        p=l.split()
        if not p or p[0] not in ('a','b'):continue
        i=int(p[1])-1;x=A[i][int(p[2])-1] if p[0]=='a' else w[i]
        val0=F(p[-1]);largest=max(largest,F((x-iv(val0)).mag(),2**precision)/max(1,abs(val0)))
    print('Maximum scaled difference across all 630 stored coefficients:',float(largest))
    assert largest<F(1,10**35)
    return A,w
if __name__=='__main__':construct(sys.argv[1] if len(sys.argv)>1 else 'first')
