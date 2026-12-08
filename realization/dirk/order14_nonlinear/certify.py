"""Existence certificate for a 20-stage DIRK method of order 14 (branch W), ball arithmetic (python-flint).
All equations are set up again; only the approximate parameters z (and root choices through approximate nodes) are read.
Unknown (18): a,x,y,ka10,c9,c10 | th,xi,ka5,x6,ka7,x7,ka9 | k3,k4 (reflected) | reflected nodes x5,x8,x9. Two are fixed.
Equations (16): node equations c9,c10,x5,x8,x9; 8 of the 12 pairings; t_20, sum b t^2, sum b c t^2.
usage: python3 certify.py ZFILE [shift|form]     (the two modes must fail)"""
import sys
from flint import acb, arb, acb_mat, ctx, fmpq
import itertools
ctx.prec=1400; MODE=sys.argv[2] if len(sys.argv)>2 else ''
N=8; O=acb(0); I1=acb(1)
mag=lambda v: float(abs(v.real.mid())+abs(v.imag.mid())) if True else 0
def nz(v): return not v.contains(0)
class Path:                                   # choices are made at the center and replayed
    def __init__(s): s.rec=[]; s.play=False; s.i=0
    def get(s,f):
        if s.play: v=s.rec[s.i]; s.i+=1; return v
        v=f(); s.rec.append(v); return v
path=Path()
def solve(Mx,rhs):                            # square system, list of right sides (columns)
    n=len(Mx); X=acb_mat(n,n,[e for r in Mx for e in r]).solve(acb_mat(n,len(rhs[0]),[e for r in rhs for e in r])); return [[X[i,k] for k in range(len(rhs[0]))] for i in range(n)]
def rows_for(Mx,n):
    """n independent rows of Mx (n columns), chosen by elimination at the center"""
    def f():
        W=[[acb(e.mid()) for e in r] for r in Mx]; left=list(range(len(W))); out=[]; cols=list(range(n))
        for _ in range(n):
            sc={i:max(mag(e) for e in W[i]) for i in left}
            b=max(((mag(W[i][c]),i,c) for i in left for c in cols)); assert b[0]>1e-60,'rank'
            _,i,c=b; out.append(i); left.remove(i); cols.remove(c)
            for k in left:
                g=acb((W[k][c]/W[i][c]).mid())
                W[k]=[acb((p-g*q).mid()) for p,q in zip(W[k],W[i])]
        return sorted(out)
    return path.get(f)
def sel(Mx,rhs,n): r=rows_for(Mx,n); return [v[0] for v in solve([Mx[i] for i in r],[[rhs[i]] for i in r])]
dot=lambda u,v: sum((p*q for p,q in zip(u,v)),O)
J=lambda u:[O]+[u[i]/(i+1) for i in range(N)]
T=lambda u:[O]+u[:-1]
lc=lambda a,u,b,v:[a*p+b*q for p,q in zip(u,v)]
mono=lambda k:[acb(int(i==k)) for i in range(N+1)]
ev=lambda y:[y**k for k in range(N+1)]
Id=lambda j:[mono(k) for k in range(1,j+1)]
def argmax(v): return path.get(lambda: max(range(len(v)),key=lambda i:mag(v[i])))
def cut(U,nu):
    v=[dot(nu,u) for u in U]; k=argmax(v); assert nz(v[k]); return [lc(1,u,-v[i]/v[k],U[k]) for i,u in enumerate(U) if i!=k]
def coords(U,S):                              # coordinates of vectors S (in span U) in the basis U
    m=len(U); Mx=[[u[i] for u in U] for i in range(1,N+1)]; r=rows_for(Mx,m); X=solve([Mx[i] for i in r],[[s[i+1] for s in S] for i in r]); return [[X[i][k] for i in range(m)] for k in range(len(S))]
def step(U,V,j,ka,x,Vt=None):
    """functional nu on U = U(j) that kills (J-ka)V and (t-x)Vt (Vt = V, or V without the vector Ju if ka = 0), and the remaining equations"""
    m=len(U); S=[lc(1,J(v),-ka,v) for v in V]+[lc(1,T(v),-x,v) for v in (V if Vt is None else Vt)]; X=coords(U,S)
    drop=path.get(lambda: None)
    if len(X)==m: X,last=X[:-1],X[-1]
    else: last=None; assert len(X)==m-1
    # nullvector of the (m-1) x m matrix X: fix one coordinate
    def choose():
        best=None
        for p in range(m):
            try:
                w=solve([[acb(r[i].mid()) for i in range(m) if i!=p] for r in X],[[acb(-r[p].mid())] for r in X]); s=max(mag(v[0]) for v in w)
                if best is None or s<best[0]: best=(s,p)
            except ZeroDivisionError: pass
        return best[1]
    p=path.get(choose); w=solve([[r[i] for i in range(m) if i!=p] for r in X],[[-r[p]] for r in X]); n=[v[0] for v in w]; n.insert(p,I1)
    Mx=[[u[i] for i in range(1,j+1)] for u in U]     # extend to t P_{j-1}: zero outside chosen coordinates
    cols=rows_for([[Mx[k][i] for k in range(m)] for i in range(j)],m); w=solve([[Mx[k][c] for c in cols] for k in range(m)],[[v] for v in n])
    nu=[O]*(N+1)
    for c,v in zip(cols,w): nu[c+1]=v[0]
    return nu,([] if last is None else [dot(n,last)])
def without(U,w):                             # basis of U in which w replaces one vector; returns (basis, basis without w)
    c=coords(U,[w])[0]; k=argmax(c); assert nz(c[k]); r=[u for i,u in enumerate(U) if i!=k]; return [w]+r,r
def last_stages(U6,U5,ka,x9,x10):
    u=U5[0]; V,Vt=without(U6,J(u)); n9,e9=step(Id(7),V,7,O,x9,Vt); NZ.append(('stage 9 functional on U(5)',dot(n9,u))); U7=cut(Id(7),n9); U6=cut(V,n9)
    n10,e10=step(U7,U6,7,ka,x10); U7=cut(U7,n10); U6=cut(U6,n10); return U6,U7,n9,n10,e9+e10
def left(z):
    a,x,y,ka,c9,c10=z; da=ev(a); dx=ev(x); dy=ev(y)
    U4=cut(cut(Id(4),da),[dot(da,J(mono(k))) if k<N else O for k in range(N+1)])
    s=solve([[dot(dx,J(u)),dot(da,J(J(u)))] for u in U4],[[dot(dx,J(J(u)))] for u in U4]); k6,t7=s[0][0],s[1][0]
    U5=cut(Id(5),da); sg=[O]+[(dot(dx,J(mono(k)))-t7*dot(da,J(mono(k)))) if k<N else O for k in range(1,N+1)]
    U5=cut(cut(U5,sg),dx); s=solve([[dot(da,J(u)),dot(dy,u)] for u in U5],[[dot(dy,J(u))] for u in U5]); t8,k8=s[0][0],s[1][0]
    n7=lc(1,dx,-t7,da); n8=lc(1,dy,-t8,da); n7[0]=n8[0]=O; U6=cut(cut(Id(6),n7),n8); U5=cut(U5,n8)
    V6,V7,n9,n10,eq=last_stages(U6,U5,ka,c9,c10); c=[a,x,y,c9,c10]; t=[I1,t7,t8]
    for n,m in ((n9,4),(n10,5)):
        r=sel([[w**k for w in c[:m]] for k in range(1,8)],n[1:8],m); assert nz(r[-1]); t.append(-dot(r[:-1],t)/r[-1])
    st=[(5,O,a,[O]+da[1:]),(5,k6,x-k6,sg),(6,O,x,n7),(6,k8,y,n8),(7,O,c9,n9),(7,ka,c10,n10)]
    return V6,V7,[O]+c,[O]+t,eq,st
def right(z):
    th,xi,ka5,x6,ka7,x7,ka9,x5,x8,x9=z; nu=[O,I1]
    for j in range(1,5): nu.append(xi*nu[j]/(j+1-th))
    f=1; s=[O]
    for j in range(1,6): f*=j; s.append(nu[j]*f)
    s+=[O]*(N-5)
    if FORM: s[4]+=acb(arb(10)**-40)  # control: one moment changed after Newton's method
    U5=cut(Id(5),s); U4=cut(cut(Id(4),s),[dot(s,J(mono(k))) if 1<=k<=4 else O for k in range(N+1)]); eq=[]
    n5,e=step(U5,U4,5,ka5,x5); eq+=e; U4=cut(U4,n5); U5=cut(U5,n5); u=U4[0]; V,Vt=without(U5,J(u))
    n6,e=step(Id(6),V,6,O,x6,Vt); assert not e; U6=cut(Id(6),n6); U5=cut(V,n6)
    n7,e=step(U6,U5,6,ka7,x7); assert not e; U6=cut(U6,n7); U5=cut(U5,n7)
    V6,V7,n8,n9,e=last_stages(U6,U5,ka9,x8,x9); return V6,V7,eq+e,[(5,O,xi,s),(5,ka5,x5,n5),(6,O,x6,n6),(6,ka7,x7,n7),(7,O,x8,n8),(7,ka9,x9,n9)]
WORDS=[w for l in range(7) for w in itertools.product((0,1),repeat=l)]
def columns(A,C,L):
    n=len(C); D={():(mono(0),[I1]*n)}
    for w in WORDS:
        if 0<len(w)<=L:
            P,c=D[w[1:]]; D[w]=(J(P),[dot(A[i],c) for i in range(n)]) if w[0]==0 else (T(P),[C[i]*c[i] for i in range(n)])
    return [D[w] for w in WORDS if len(w)<=L]
NZ=[]                                          # (name, ball) to be certified nonzero
def tableau(th,xi,k1,k2,st):
    s3=st[0][3]; f=[1,1,2,6,24,120]; x=[None]+[s3[j]/f[j] for j in range(1,6)]; a=[None]+[x[j+2]-k2*x[j+1] for j in range(1,4)]
    D=a[2]*a[2]-a[1]*a[3]; th1=(2*a[2]*a[2]-a[1]*3*a[3])/D; xi1=(a[2]*3*a[3]-a[3]*2*a[2])/D; t=[None,a[2]-k1*a[1],a[3]-k1*a[2]]; k0=t[2]/t[1]
    NZ.extend([('D',D),('t1',t[1])]); g=lambda m:[O]+[m[j]*f[j] for j in range(1,len(m))]+[O]*(N+1-len(m))
    stages=[(2,k0,2*k0,g(t)),(3,k1,xi1+th1*k1,g(a)),(4,k2,xi+(th-1)*k2,g([None]+x[2:6]))]+st; A=[[O]]; C=[O]
    for j,ka,xx,nu in stages:
        n=len(C); E=columns(A,C,j-1); Mx=[c for P,c in E]; r=rows_for(Mx,n)
        def row(phi): return [v[0] for v in solve([Mx[i] for i in r],[[dot(phi,E[i][0])] for i in r])]
        p1=[dot(nu,lc(1,J(mono(k)),-ka,mono(k))) if k<N else O for k in range(N+1)]; p2=[-dot(nu,lc(1,T(mono(k)),-xx,mono(k))) if k<N else O for k in range(N+1)]
        def make(e):
            q1=p1[:]; q2=p2[:]; q1[0]-=ka*e; q2[0]+=xx*e; gg=row(q1); mm=row(q2); m=[q/(c-xx) for q,c in zip(mm,C)]; return gg,m,e+sum(m,O)
        z0=make(O)[2]; z1=make(I1)[2]
        if path.get(lambda: mag(z1-z0)>1e-30): e=(1-z0)/(z1-z0); NZ.append(('z1-z0 stage %d'%(n+1),z1-z0))
        else: e=O
        gg,m,zz=make(e); NZ.append(('z stage %d'%(n+1),zz))
        A=[q+[O] for q in A]+[[(gg[i]+sum((m[k]*A[k][i] for k in range(n)),O)-ka*m[i])/zz for i in range(n)]+[ka]]; C=C+[xx]
    return A,C
def refl(f):
    out=[O]*(N+1)
    from math import comb
    for k,a in enumerate(f):
        for i in range(k+1): out[i]+=a*comb(k,i)*(-1)**i
    return out
def B(f,g): h=refl(f); return sum((h[i]*g[k]/(i+k+1) for i in range(N+1) for k in range(N+1)),O)
def trees(cL,tL,A2,C2):
    n=10; E=columns(A2,C2,6); Mx=[c for P,c in E]; r=rows_for(Mx,n); X=solve([[Mx[i][k] for i in r] for k in range(n)],[[acb(int(i==k)) for i in range(n)] for k in range(n)])
    om=[[sum((X[q][k]*E[i][0][d] for q,i in enumerate(r)),O) for d in range(N+1)] for k in range(n)]; eta=[];xi=[];yy=[];rho=[]; mom=lambda g,m: sum((g[k]/(k+m+1) for k in range(N+1)),O)
    for i in range(n):
        y=1-C2[i]; w=refl(om[i]); g=[-y*w[0]]+[w[k-1]-y*w[k] for k in range(1,N+1)]
        p=sel([[(c-y)*c**m for c in cL] for m in range(7)]+[[(c-y)*t for c,t in zip(cL,tL)]],[mom(g,m) for m in range(7)]+[O],6); rho.append(p)
        eta.append(mom(w,0)-sum(p,O)); xi.append(-dot(p,tL)); yy.append(y)
    w=[-sum((refl(om[i])[k] for i in range(n)),O) for k in range(N+1)]; w[0]+=1
    co=sel([[c**m for c in cL] for m in range(7)]+[tL],[mom(w,m) for m in range(7)]+[O],6); bL=[co[j]+sum((rho[i][j] for i in range(n)),O) for j in range(6)]
    for i in range(n): NZ.append(('eta %d'%(20-i),eta[i]))
    return bL+eta,cL+yy,tL+[p/q for p,q in zip(xi,eta)]
KEEP={}; FORM=[]
def F(z,allp=False):
    NZ.clear(); path.i=0
    U6,U7,cL,tL,e1,stL=left(z[:6]); V6,V7,e2,stR=right(z[6:13]+z[15:18]); A2,C2=tableau(z[6],z[7],z[13],z[14],stR); b,c,t=trees(cL,tL,A2,C2)
    P=[B(v,g(u)) for g in (lambda u:u,J,T) for v in V6 for u in U6]            # X, Y, Z: index 4*type+2*iv+iu
    S0=sum((p*q*q for p,q in zip(b,t)),O); S1=sum((p*q*q*r for p,q,r in zip(b,t,c)),O); KEEP.update(U6=U6,V6=V6,cL=cL,C2=C2,b=b,c=c,t=t,stL=stL,A2=A2)
    return e1+e2+[t[6],S0,S1]+P
def relation(U):                               # sum al_i u_i + be_i J u_i + ga_i t u_i = 0
    W=[g(u) for g in (lambda u:u,J,T) for u in U]; Mx=[[w[i] for w in W] for i in range(1,N)]
    p=5; r=rows_for([m[:p] for m in Mx],5); w=solve([Mx[i][:p] for i in r],[[-Mx[i][p]] for i in r]); return [v[0] for v in w]+[I1]
if __name__=='__main__':
    z=[acb(arb(s)) for s in open(sys.argv[1]).read().split()]; assert len(z)==18
    r0=F(z); path.play=True; n=18
    # Newton at the center; choose equations and unknowns in double precision
    import numpy as np, scipy.linalg as sl
    def jac(z,h=None):
        h=h or acb(arb(10)**-60); f0=F(z); out=[]
        for k in range(18): q=z[:]; q[k]=q[k]+h; out.append([(a-b)/h for a,b in zip(F(q),f0)])
        return f0,out
    f0,Jc=jac(z); Jd=np.array([[float(v.real.mid()) for v in c] for c in Jc]).T; sc=abs(Jd).max(1); Jd=Jd/sc[:,None]
    pr=sorted(sl.qr(Jd[8:].T,pivoting=True)[2][:8]+8); eqs=list(range(8))+[int(i) for i in pr]; cols=sorted(int(i) for i in sl.qr(Jd[eqs],pivoting=True)[2][:16]); fixed=[k for k in range(18) if k not in cols]
    print('pairings used',[i-8 for i in pr],'fixed unknowns',fixed,'cond %.1e'%np.linalg.cond(Jd[np.ix_(eqs,cols)]))
    for it in range(8):
        f0,Jc=jac(z); m=max(float(abs(f0[i])) for i in eqs); print('Newton',it,'residual %.1e'%m,flush=True)
        if m<1e-200: break
        d=solve([[acb(Jc[c][i].mid()) for c in cols] for i in eqs],[[-f0[i]] for i in eqs])
        for c,v in zip(cols,d): z[c]=acb((z[c]+v[0]).real.mid())
    if MODE=='form': FORM.append(1)
    if MODE=='shift': z[cols[0]]+=acb(arb(10)**-120)
    # certificate: polydisc of radius R around the center
    R=arb(10)**-70; r=arb(10)**-130; h=arb(10)**-150
    disc=lambda v,s: acb(arb(v.real.mid(),s),arb(0,s))
    zR=[disc(v,R) if k in cols else v for k,v in enumerate(z)]; FR=F(zR); Mb=[FR[i].abs_upper() for i in eqs]; ok=all(v.is_finite() for v in FR); print('finite on the polydisc of radius 1e-70:',ok,' max|F| there %.1e'%max(float(v) for v in Mb)); assert ok
    f0=F(z); D=[]
    for c in cols: q=z[:]; q[c]=q[c]+acb(h); fq=F(q); D.append([(fq[i]-f0[i])/acb(h) for i in eqs])
    # |(F(c+h)-F(c))/h - F'| <= M h / (R (R-h)) (Cauchy)
    Dm=[[D[k][i]+acb(arb(0,Mb[i]*h/(R*(R-h))),arb(0,Mb[i]*h/(R*(R-h)))) for k in range(16)] for i in range(16)]
    Y=solve([[acb(v.mid()) for v in rr] for rr in Dm],[[acb(int(i==k)) for k in range(16)] for i in range(16)]); Y=[[acb(v.mid()) for v in rr] for rr in Y]
    # column scaling by the size of the Newton map: use the maximum norm
    mx=lambda L: max(L,key=float)
    YF=mx([dot(Y[i],[f0[e] for e in eqs]).abs_upper() for i in range(16)])
    q1=mx([sum((( (I1 if i==k else O)-dot(Y[i],[Dm[l][k] for l in range(16)])).abs_upper() for k in range(16)),arb(0)) for i in range(16)])
    q2=mx([sum((Y[i][l].abs_upper()*Mb[l] for l in range(16)),arb(0)) for i in range(16)])*2*256*r/(R-r)**2/1
    print('|Y F(c)| <= %.1e, |I - Y F\'(c)| <= %.1e, second order term <= %.1e'%(float(YF),float(q1),float(q2)))
    ok=bool(YF+(q1+q2)*r<r) and bool(q1+q2<1); print('UNIQUE ZERO within 1e-130 of the center:',ok); assert ok,'certificate fails'
    zr=[disc(v,r) if k in cols else v for k,v in enumerate(z)]; F(zr); lst=list(NZ); U6,V6,cL,C2,b,c,t=[KEEP[k] for k in ('U6','V6','cL','C2','b','c','t')]; stL=KEEP['stL']
    path.play=False; path.rec=[]
    ru=relation(U6); rv=relation(V6); rows=[]    # relations between the 12 pairings; order u1 u2 Ju1 Ju2 tu1 tu2
    for iv in range(2): w=[O]*12; [w.__setitem__(4*g+2*iv+iu,ru[2*g+iu]) for g in range(3) for iu in range(2)]; rows.append(w)
    for iu in range(2):                          # B(v,u)=X, B(Jv,u)=Y, B(tv,u)=X-Z
        w=[O]*12
        for iv in range(2): w[2*iv+iu]=rv[iv]+rv[4+iv]; w[4+2*iv+iu]=rv[2+iv]; w[8+2*iv+iu]=-rv[4+iv]
        rows.append(w)
    oth=[i for i in range(12) if i+8 not in pr]; lst.append(('4x4 determinant for the other pairings',acb_mat(4,4,[w[i] for w in rows for i in oth]).det()))
    k3,k4=acb(fmpq(1,10)),acb(fmpq(3,20)); NZ.clear(); A1,C1=tableau(O,z[0] if 0 not in cols else zr[0],k3,k4,stL); lst+=[('left '+n_,v) for n_,v in NZ]
    al=C1; be=C2; lst+=[('left nodes %d %d'%(i+1,j+1),al[i]-al[j]) for i in range(10) for j in range(i)]+[('right nodes %d %d'%(20-i,20-j),be[i]-be[j]) for i in range(10) for j in range(i)]+[('nodes %d %d'%(i+1,20-j),al[i]-1+be[j]) for i in range(10) for j in range(10)]
    # defects on the left half: F_6 determined on stages 2..6, F_7 on 2..8
    def defects(L): return [[p-sum((P[k]*C1[i]**k for k in range(N+1)),O) for i,p in enumerate(col)] for P,col in columns(A1,C1,L)]
    WORDS.extend(itertools.product((0,1),repeat=7))
    for L,m in ((6,5),(7,7)):
        M_=[v[1:1+m] for v in defects(L)]; rr=rows_for(M_,m); lst.append(('minor of F_%d on stages 2..%d'%(L,m+1),acb_mat(m,m,[e for i in rr for e in M_[i]]).det()))
    Kp=lambda s: s*sum((a_*s**k for k,a_ in enumerate(KC)),O)          # K = t P_6^{(1,1)}(2t-1), proportional to (d/dt)(Legendre P_7) times t
    from math import comb
    P7=[(-1)**(7+k)*comb(7,k)*comb(7+k,k) for k in range(8)]; KC=[acb((k+1)*P7[k+1]) for k in range(7)]
    idx=[i for i in range(16) if i not in (0,6)]; M_=[[t[i],c[i]*t[i],Kp(c[i])] for i in idx]; rr=rows_for(M_,3); lst.append(('det of t, ct, K(c) on three stages of W',acb_mat(3,3,[e for i in rr for e in M_[i]]).det()))
    bad=[n_ for n_,v in lst if not nz(v)]; sm=sorted(((float(abs(v).mid()),n_) for n_,v in lst))[:6]
    print(len(lst),'quantities certified nonzero:',not bad,bad[:5],'\nsmallest:',[(n_,'%.1e'%v) for v,n_ in sm]); assert not bad
    print('b on W:',[f'{float(v.real.mid()):.6g}' for v in b]); print('defect t:',[f'{float(v.real.mid()):.4g}' for v in t]); print('ALL HYPOTHESES CERTIFIED')
