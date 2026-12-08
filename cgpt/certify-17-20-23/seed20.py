"""A two-sided 7+6 parametrization of the moving 13-stage order-nine seed."""
from visible20 import *
from iv import independent
def rk4(x,y,d):
    x,y=x/d,y/d;K=6*x*y-4*(x+y)+3
    a32=y*(y-x)/(2*x*(1-2*x));a42=(1-x)*(x+y-1-(2*y-1)*(2*y-1))/(2*x*(y-x)*K)
    a43=(1-2*x)*(1-x)*(1-y)/(y*(y-x)*K)
    b2=(2*y-1)/(12*x*(y-x)*(1-x));b3=(1-2*x)/(12*y*(y-x)*(1-y));b4=K/(12*(1-x)*(1-y))
    return [[d*u for u in row] for row in [[],[x],[y-a32,a32],[1-a42-a43,a42,a43],[1-b2-b3-b4,b2,b3,b4]]]
def ipow(x,j):return b.pw(x,j)[-1]
def act(A,v):return [apply(r,v) for r in A]
def inp():
    A=[[iv(0)]*13 for _ in range(13)];w=[iv(0)]*13
    for line in (src20/'s20_47_e2_B.seed').read_text().splitlines():
        p=line.split()
        if p[:2]==['#','y6']:y6=iv(p[2])
        if p[0]=='a': A[int(p[1])-1][int(p[2])-1]=iv(p[3])
        if p[0]=='b': w[int(p[1])-1]=iv(p[2])
    c=[sum(r,iv(0)) for r in A]
    r=[1-z for z in c[::-1]]
    ra=[[A[12-j][12-i]*w[12-j]/w[12-i] for j in range(i)] for i in range(6)]
    ur=[z*z/2-v for z,v in zip(r,act(ra,r))]
    th=ur[4]/ur[3]
    return [*c[1:7],A[2][1],A[3][1],A[3][2],A[6][5],r[1],r[2],r[3],r[5],th,w[9],y6],A,w
def seed(v,detail=False):
    z=iv(0);one=iv(1)
    c=[z]+v[:6];a32,a42,a43,free=v[6:10];r2,r3,r4,r6,th,split=v[10:16]
    A=[[],[c[1]],[c[2]-a32,a32],[c[3]-a42-a43,a42,a43]]
    q=[y-x*x/2 for y,x in zip(act(A,c),c)]
    cq=[x*y for x,y in zip(c,q)];qc=[x*x for x in c]
    annih,=kernel([q[1:4],cq[1:4]])
    eq=[apply(annih,act(A,q)[1:]),apply(annih,[y-x*x*x/3 for y,x in zip(act(A,qc),c)][1:])]
    q+= [z]*3;cq+=[z]*3
    for i in range(4,7):
        x=c[i];M=[[one]*i,c[:i],qc[:i],q[:i]];rhs=[x,x*x/2,x*x*x/3,z]
        if i>4:M.append([l-ell*ipow(t,3) for l,t in zip(cq[:i],c)]);rhs.append(-ell*ipow(x,4)/4)
        if i==6:M.append([z]*5+[one]);rhs.append(free)
        row=square(M,rhs);A.append(row)
        if i==4:ell=apply(row,cq)/(apply(row,[ipow(t,3) for t in c])-ipow(x,4)/4)
    r=[z,r2,r3,r4,r4,r6];R=rk4(r2,r3,r4)
    # Only row 5 changes; no earlier stage uses stage 5.
    R[4]=[(1-th)*p+th*t for p,t in zip(R[4],R[3]+[z])]
    ur=[x*x/2-y for x,y in zip(r,act(R,r))]
    def interp(Y,n):
        return square([b.pw(x,n-1) for x in r[1:n+1]],[y/u for y,u in zip(Y[1:],ur[1:])][:n])
    def residual(j):return [y-ipow(x,j+1)/(j+1) for y,x in zip(act(R,[ipow(s,j) for s in r]),r)]
    pp=interp(residual(2),2);gg=interp(residual(3),3)
    ll=interp(act(R,ur),2);hh=interp(act(R,[s*u for s,u in zip(r,ur)]),3)
    # Stage 6, with the defect ur6=r6²/2-row*r as an eliminated variable.
    polys=[pp,gg,ll,hh];x=r6
    inp=[[ipow(y,2) for y in r],[ipow(y,3) for y in r],ur,[s*u for s,u in zip(r,ur)]]
    M=[[one]*5];rhs=[x]
    for p,g,vv in zip(polys,inp,[ipow(x,3)/3,ipow(x,4)/4,z,z]):
        t=b.ev(p,x);M.append([g[i]+t*r[i] for i in range(5)]);rhs.append(vv+t*x*x/2)
    R.append(square(M,rhs));ur.append(x*x/2-apply(R[-1],r))
    c += [1-x for x in reversed(r)]
    live=[0]+list(range(4,13));uniq=[j for j in live if j!=9]
    w=[z]*13
    for i,a in zip(uniq,square([[ipow(c[i],j) for i in uniq] for j in range(9)],[iv(F(1,j+1)) for j in range(9)])):w[i]=a
    w[9]=split;w[8]-=split
    delta=[z]*7+[w[i]*u for i,u in zip(range(7,13),ur[::-1])]
    rs=[1-x for x in c];left=[0,4,5,6]
    rhs=[-sum(delta[i]*ipow(rs[i],j) for i in range(7,13)) for j in range(4)]
    for i,a in zip(left,square([[ipow(rs[i],j) for i in left] for j in range(4)],rhs)):delta[i]=a
    eq += [sum(d*ipow(s,j) for s,d in zip(rs,delta)) for j in (4,5,6)]
    V=[];Y=[]
    for i,(s,bi,di) in enumerate(zip(rs,w,delta)):
        V.append([bi,bi*s,bi*s*s,bi*ipow(s,3),di,di*s])
        Y.append([bi*s,bi*s*s/2-di,bi*ipow(s,3)/3+di*b.ev(pp,s),bi*ipow(s,4)/4+di*b.ev(gg,s),di*b.ev(ll,s),di*b.ev(hh,s)])
    rhs=[[Y[j][k]-sum(V[i][k]*A[i][j] for i in range(j+1,7)) for j in range(7)] for k in range(6)]
    links=solve(list(zip(*V[7:])),rhs)
    for i,row in enumerate(links,7):A.append(row+[R[12-j][12-i]*w[j]/w[i] for j in range(7,i)])
    t=[p-ipow(x,4)/4 for x,p in zip(c,act(A,[ipow(x,3) for x in c]))]
    eq += [sum(bi*ipow(x,4)*y for bi,x,y in zip(w,rs,t)),sum(di*x*x*y for di,x,y in zip(delta,rs,t)),sum(bi*y*y for bi,y in zip(w,t))]
    if detail:return A,w,c,t
    return eq
if __name__=='__main__':
    v,A,w=inp();print('Seed residuals',list(map(show,seed(v))))
    AA,ww,c,t=seed(v,True)
    print('Reconstruction',show(iv(0)+max((val(x-y) for r,s in zip(AA,A) for x,y in zip(r,s)),key=lambda x:x.mag())))
