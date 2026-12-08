"""Compare all 496 coefficients of the enclosed tableau against the project export."""
from rank16 import *
from join16 import root

def check():
    V,h=run();pre=prepare(V)
    ok,box=krawczyk(lambda x:equations(pre,x),h,iv('1e-70').mag())
    assert ok=='PASSED'
    H,ro,eta,b1,_=equations(pre,box,True)
    L=b.left_half(b.left_functionals(*V[:7]),iv(F(1,3)))
    c=V[7]; left=[t for t in L.rows if t[0]>=7]
    rhs=[r for o,r,f in H.rows if o>=7]
    M=[[x*y for x,y in zip(f,b.pw(c,7))] for o,r,f in H.rows if o>=7]
    rows=solve(M,rhs)
    beta=[[pair([0]*k+[1],[0]*j+[1]) for k in range(8)] for j in range(9)]
    m=[[b.dot(row,col) for row in beta] for col in zip(*rows)]
    rho=[[iv(0)]*14 for _ in eta];w=[iv(0)]*14
    for k,j in enumerate(b.WL):
        w[j]=b1[k]
        for i,r in enumerate(ro):rho[i][j]=r[k]
    A=[list(r)+[iv(0)]*(31-len(r)) for r in L.A]
    for i in reversed(range(17)):
        links=[c*H.A[j][i] for j in range(i+1,17)]
        v=[m[i][k+1]/(k+1)-sum((z*m[j][k] for j,z in enumerate(links,i+1)),iv(0)) for k in range(8)]
        n=len(left)
        u=square([[f[k] for _,_,f in left] for k in range(n)],v[:n])
        assert all((b.dot(u,[f[k] for _,_,f in left])-v[k]).has0() for k in range(8))
        row=[(b.dot(u,[r[j] for _,r,_ in left])+b.dot(links,[r[j] for r in rho[i+1:]])-
              sum((rho[i][l]*L.A[l][j] for l in range(j+1,14)),iv(0)))/eta[i] for j in range(14)]
        A.append(row+[z*t/eta[i] for z,t in reversed(list(zip(links,eta[i+1:])))] + [iv(0)]*(i+1))
    w+=eta[::-1]
    actual={(i,j):A[i][j] for i in range(31) for j in range(i)}
    actual.update({(i,None):v for i,v in enumerate(w)})
    ref={}
    for line in (root/'realization/one_more/order16_31/methods/s31_p16_first.txt').read_text().splitlines():
        v=line.split()
        if v and v[0] in ('a','b'):ref[int(v[1])-1,int(v[2])-1 if v[0]=='a' else None]=F(v[-1])
    worst=0
    for key,t in actual.items():
        x=ref.get(key,F(0))
        delta=iv(t)-iv(x)
        assert delta.has0() or delta.mig() < iv(max(1,abs(x))*F(1,10**110)).mag(),(key,b.show(delta))
        worst=max(worst,F(delta.mag(),2**P)/max(1,abs(x)))
    print('All',len(actual),'coefficients checked. Maximum scaled distance to the stored decimal:',float(worst))
if __name__=='__main__':check()
