"""The three tree equations of branch W: t_20 = 0, sum b t^2 = 0, sum b c t^2 = 0, from the reduced data (no join).
Left W-stages 1,5,7,8,9,10 with defect t; right half = reflected half with tableau (A2,C2), b2 = 1."""
from hpfun import *
def ev(y): return [y**k for k in range(N+1)]
def lsq(Mr,rhs):
    """solve a consistent overdetermined system (normal equations); returns x, residual"""
    m=len(Mr); n=len(Mr[0]); G=mp.matrix(n,n); g=mp.matrix(n,1)
    for i in range(n):
        for k in range(i,n): G[i,k]=G[k,i]=sum((Mr[r][i]*Mr[r][k] for r in range(m)),mpf(0))
        g[i]=sum((Mr[r][i]*rhs[r] for r in range(m)),mpf(0))
    x=list(mp.lu_solve(G,g)); return x,max(abs(dot(Mr[r],x)-rhs[r]) for r in range(m))/(max(abs(v) for v in rhs)+mpf(10)**-40)
def leftW(a,x,y,ka10,near):
    """near: approximate c_9, c_10"""
    I=lambda j:[mono(k) for k in range(1,j+1)]; st=[]; nc9,nc10=near
    tr=lambda v,j:[mpf(0)]+v[1:j+1]+[mpf(0)]*(N-j)
    k6=x*(x-a)/(3*(2*x-a)); c6=x-k6; st.append((5,mpf(0),a,tr(ev(a),5)))
    U5=cut(I(5),ev(a)); U4=cut(cut(I(4),ev(a)),[mpf(0)]+[a**(k+1)/(k+1) for k in range(1,N+1)])
    v=func(U5,S(U4,k6,c6),5); st.append((5,k6,c6,v)); U5=cut(U5,v)
    da=lambda u:dot(ev(a),u)
    k=max(range(3),key=lambda i:abs(da(J(U5[i])))); t7=dot(ev(x),J(U5[k]))/da(J(U5[k])); e2=max(abs(dot(ev(x),J(u))-t7*da(J(u))) for u in U5)
    assert e2<EPS,nstr(e2,5)
    n7=lc(1,ev(x),-t7,ev(a)); n7[0]=mpf(0); st.append((6,mpf(0),x,tr(n7,6))); U6=cut(I(6),n7); U5=cut(U5,n7)
    (p,q),(r,s)=[(da(J(u)),dot(ev(y),u)) for u in U5]; g=[dot(ev(y),J(u)) for u in U5]; D=p*s-q*r; t8=(g[0]*s-q*g[1])/D; k8=(p*g[1]-r*g[0])/D
    n8=lc(1,ev(y),-t8,ev(a)); n8[0]=mpf(0); st.append((6,k8,y,tr(n8,6))); U6=cut(U6,n8); U5=cut(U5,n8)
    Ju=J(U5[0]); R,piv=rref([[u[i] for u in U6]+[Ju[i]] for i in range(N+1)],nc=4); c=[mpf(0)]*4
    for r_,k in zip(R,piv): c[k]=r_[4]
    k=max(range(4),key=lambda i:abs(c[i])); U6r=[u for i,u in enumerate(U6) if i!=k]
    c9=root(I(7),U6,mpf(0),3,nc9,rel=U6r); v9=func(I(7),S(U6,0,c9),7); st.append((7,mpf(0),c9,v9)); U7=cut(I(7),v9); U6=cut(U6,v9)
    c10=root(U7,U6,ka10,3,nc10); v10=func(U7,S(U6,ka10,c10),7); st.append((7,ka10,c10,v10)); U7=cut(U7,v10); U6=cut(U6,v10)
    nodes=[a,x,y,c9]; t=[mpf(1),t7,t8]; e=[]
    for v,z in ((v9,c9),(v10,c10)):
        nd=nodes if z is c9 else nodes+[c10]
        co,er=lsq([[w**k for w in nd] for k in range(1,8)],v[1:8]); e.append(er)
        t.append(-sum((co[i]*t[i] for i in range(len(t))),mpf(0))/co[len(t)]); e.append(sum((co[i]*nd[i]*t[i] for i in range(len(nd))),mpf(0)))
    return dict(U6=U6,U7=U7,st=st,c=[mpf(0),a,x,y,c9,c10],t=[mpf(0)]+t,ka=[k6,k8],c6=c6,err=e)
def right_rows(A,C):
    """hat tableau on n stages: combinations of words of length <= 6 equal to unit columns; returns their polynomials"""
    n=len(C); basis=[]; layer=[(mono(0),[mpf(1)]*n)]
    def add(P,c):
        v=c+P
        for b,k in basis:
            if v[k]!=0: g=v[k]; v=[q-g*w for q,w in zip(v,b)]
        k=max(range(n),key=lambda i:abs(v[i]))
        if abs(v[k])<EPS: return False
        basis.append(([q/v[k] for q in v],k)); return True
    add(*layer[0]); deg=0
    while len(basis)<n:
        new=[]; deg+=1; assert deg<=6
        for P,c in layer:
            for e in ((J(P),[dot(A[i],c) for i in range(n)]),(T(P),[C[i]*c[i] for i in range(n)])):
                new.append(e); add(*e)
        layer=new
    out=[None]*n                      # back substitution
    for m in range(n-1,-1,-1):
        v,k=basis[m]; v=v[:]
        for l in range(m+1,n):
            w,kk=basis[l]; g=v[kk]
            if g!=0: v=[q-g*r for q,r in zip(v,out[kk])]
        out[k]=v
    for k in range(n): assert all(abs(out[k][i]-(i==k))<EPS*1000 for i in range(n))
    return [o[n:] for o in out]
def tree_eqs(L,A2,C2):
    """returns t_20 (scaled), S0 = sum b t^2, S1 = sum b c t^2, sum b t P checks, and the data"""
    om=right_rows(A2,C2); n=len(C2); cL=L['c']; tL=L['t']; xi=[];eta=[];err=mpf(0);yy=[];rho=[]
    for i in range(n):
        y=1-C2[i]; w=refl(om[i])            # weight in t
        g=[-y*w[0]]+[w[k-1]-y*w[k] for k in range(1,N+1)]
        rows=[[(c-y)*c**m for c in cL] for m in range(7)]+[[(c-y)*t for c,t in zip(cL,tL)]]
        rhs=[sum((g[k]/(k+m+1) for k in range(N+1)),mpf(0)) for m in range(7)]+[mpf(0)]
        r,e=lsq(rows,rhs); err=max(err,e); rho.append(r)
        eta.append(sum((w[k]/(k+1) for k in range(N+1)),mpf(0))-sum(r)); xi.append(-dot(r,tL)); yy.append(y)
    # row b: b2 = 1 on the right half, b on the left from sum over unit rows: b = sum_i row_i + correction of weight 1 - sum om
    w=[-sum(refl(om[i])[k] for i in range(n)) for k in range(N+1)]; w[0]+=1
    co,e=lsq([[c**m for c in cL] for m in range(7)]+[tL],[sum((w[k]/(k+m+1) for k in range(N+1)),mpf(0)) for m in range(7)]+[mpf(0)]); err=max(err,e)
    bL=[co[j]+sum((rho[i][j] for i in range(n)),mpf(0)) for j in range(len(cL))]
    b=bL+eta; c=cL+yy; t=tL+[x/h for x,h in zip(xi,eta)]
    return dict(b=b,c=c,t=t,err=err,quad=max(abs(sum((b[i]*c[i]**k for i in range(len(b))),mpf(0))-mpf(1)/(k+1)) for k in range(14)),
        bt=max(abs(sum((b[i]*c[i]**k*t[i] for i in range(len(b))),mpf(0))) for k in range(8)),
        S=[sum((b[i]*c[i]**k*t[i]**2 for i in range(len(b))),mpf(0)) for k in (0,1)])
