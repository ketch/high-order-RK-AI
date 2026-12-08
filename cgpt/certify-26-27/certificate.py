"""Rational local coordinates for the three triples and final chain."""
import linear as chart
from linear import *
order=int(os.environ['RK_CERT_ORDER'])
chain=root/'realization/moderate/explicit8/data'/('t26c_1.json' if order==26 else 't27d_1.json')
dat=json.loads(chain.read_text())
tag=str(order)
opfile=here/f'opening{tag}.json'
pred=here.parent/'certify-24/predictor25.pkl' if order==26 else here/'predictor27.pkl'
ad.setup(chain,pred)
u,b=ad.u,ad.b
F2=[J(u),J(b)]
JF=[J(p) for p in F2]
G=ad.G
st=[(s[0],R(s[1]),list(map(R,s[2]))) for s in dat['stages']]
def chartpair(A,S,targets):
    M=[[ap(f,shift(p)) for f in A]+[-ap(f,p) for f in A] for p in S]
    V=ker(M)
    # Determine the projective pair in the supplied two-plane at the numerical center.
    U=[[ap(f,shift(p)) for f in targets]+[-ap(f,p) for f in targets] for p in S]
    # choose independent rows via pivoted QR of full 4-column matrix
    ids=qr(np.array([[scalar(x) for x in r] for r in U]).T,pivoting=True)[2][:3]
    startup.append(list(map(int,ids)))
    v=ker([U[i] for i in ids])[0]
    approx=mix(targets,v[:2])+mix(targets,v[2:])
    full=[mix(A,w[:len(A)])+mix(A,w[len(A):]) for w in V]
    P=tr(full); idx=cols(full)
    coeff=solve1([P[i] for i in idx],[approx[i] for i in idx])
    # Fix the free coordinates to rational numbers; no accuracy claim about these gauges is necessary.
    coeff=rational_gauge(coeff)
    w=mix(V,coeff)
    return mix(A,w[:len(A)]),mix(A,w[len(A):])
def directpair(A,S):
    V=ker([[ap(f,shift(p)) for f in A]+[-ap(f,p) for f in A] for p in S])
    assert len(V)==1
    return mix(A,V[0][:len(A)]),mix(A,V[0][len(A):])
Q=[u,shift(u),b]
# fix the two quotient parameters at rational values
cc=ker([[ap(f,p) for p in Q] for _,_,f in st[1:3]])[0]
c=mix(Q,rational_gauge(cc))
S6=G+[c]
# Check our three complement choices before applying the known dimension results
rank(S6); rank(G+Q)
op=System(opfile,ad.K)
mu=op.R9[-1][1][1:10]
# Choose a single coordinate that is nonzero on the old degree-nine row.
j=max(range(9),key=lambda k:abs(scalar(mu[k]))); chk(mu[j]); startup.append(int(j))
e=[R(0)]*10;e[j+1]=R(1)
A=annih(S6+[e],9)
n1,z1=directpair(A,[u,shift(u),b])
A=annih([J(p) for p in S6],10)
rb=G[2:]+[c]
n2,z2=chartpair(A,rb,[r[2] for r in st[4:6]])
E3=cut(S6,[n2,z2,pad(ns(z2),10)])
Y8=ker([n2[1:],z2[1:]]);Y8=[[R(0)]+w for w in Y8]
chart.record_startup=False
def fit(top,B,conditions):
    M=[[ap(f,p) for f in B] for p in conditions]; ids=cols(tr(M))
    a=solve1([M[i] for i in ids],[-ap(top,conditions[i]) for i in ids])
    F=comb((R(1),top),*zip(a,B))
    return F,[ap(F,p) for i,p in enumerate(conditions) if i not in ids]
def early(y,lam=None):
    conditions=[J(p) for p in E3]+[sh(p,y) for p in E3]
    # Quotient by the two previous order-ten rows using two zero coordinates.
    ids=cols([n2[1:],z2[1:]])
    ci=[[R(0)]*11 for _ in ids]
    for p,i in zip(ci,ids): p[i+1]=R(1)
    B=annih(conditions+ci,10)
    assert len(B)==2
    if lam is None:
        # Match the projective row modulo its two predecessors on V10.
        bases=B+[n2,z2]; ix=cols([q[1:] for q in bases])
        a=solve1([[q[i+1] for q in bases] for i in ix],[st[6][2][i+1] for i in ix])
        return a[1]/a[0]
    g=mix(B,[R(1),lam]); F=cut(E3,[g]); S7=cut(Y8,[g])
    return g,F,S7
def complement(S,F):
    selected=[J(f) for f in F]
    for p in S:
        if len(selected)==len(S): break
        L=selected+[p]; M=[pad(q,max(map(len,L))) for q in L]
        if choose(lambda:np.linalg.matrix_rank([[scalar(a) for a in q] for q in M])==len(L)):
            rank(L); selected=L
    assert len(selected)==len(S)
    return selected[len(F):]
chart.record_startup=True
y22=st[6][1]
g22,F22,S22=early(y22,early(y22))
R5=complement(S22,F22)
A3=annih([J(p) for p in S22],11)
n3,z3=chartpair(A3,R5,[r[2] for r in st[8:10]])
S4early=[J(p) for p in F22]+cut(R5,[n3,z3,ns(z3)])
Y9=[[R(0)]+v for v in ker([n3[1:],z3[1:]])]
chart.record_startup=False
def single(low,old,y):
    ix=cols([r[1:] for r in old])
    forms=[J(p) for p in low]+[sh(p,y) for p in low]
    for i in ix:
        f=[R(0)]*12; f[i+1]=R(1); forms.append(f)
    return annih(forms,11)
def upper(y26,y27,lam=None):
    g26,=single(S4early,[n3,z3],y26)
    E=cut(S4early,[g26]); Y=cut(Y9,[g26])
    old=[n3,z3,g26]; B=single(E,old,y27);assert len(B)==2
    if lam is None:
        BB=B+old; ix=cols(BB)
        a=solve1([[q[i] for q in BB] for i in ix],[st[11][2][i] for i in ix])
        return a[1]/a[0]
    g27=mix(B,[R(1),lam])
    return g26,g27,cut(E,[g27]),cut(Y,[g27])
def psi(d,a,xs):
    pi=prod(*[[1-m,R(-1)] for m in [R(0),a]+[a*t for t in ad.ratios]])
    f=[[dot(pi,[Fr(1,i+j+1) for j in range(len(pi))])/d**i for i in range(15+len(xs))]]
    for x in reversed(xs): f.insert(0,ns(f[0],x))
    return f
def top(v,detail=False):
    chart.cursor=0
    try:
        result=_top(v,detail)
        assert chart.cursor==len(decisions)
        return result
    finally:
        chart.cursor=None
def _top(v,detail):
    d,a=v[:2]; xs=[R(dat['x'][0])]+v[2:8]; y26,y27,lam,rho,y3,y2=v[8:]
    g26,g27,F,S7=upper(y26,y27,lam)
    fl=psi(d,a,xs); ij=[None]+[nJ(f) for f in fl[1:]]
    fl=[p[:13] for p in fl]; ij=[None]+[p[:13] for p in ij[1:]]
    T3=[fl[0],fl[1],ij[1]]; T5=T3+[fl[2],ij[2]]; T7=T5+[fl[3],ij[3]]
    W4,r4=fit(ij[4],T7,[J(p) for p in S7]);assert not r4
    A=annih([J(p) for p in S7],12)
    # Select five representatives of S7 modulo JF (dimension two).
    jp=[J(p) for p in F]; FF=jp[:]
    for p in S7:
        if len(FF)==7:break
        L=FF+[p]
        # certified minor selected at the center, threshold only selects a chart
        ar=np.array([[scalar(x) for x in pad(t,12)] for t in L])
        if choose(lambda: np.linalg.matrix_rank(ar)==len(L)): rank(L); FF=L
    assert len(FF)==7
    rb=FF[2:]
    M=[[ap(row,sh(p,rho)) for row in A] for p in rb]; ix=cols(tr(M))
    coeff=solve1([M[i] for i in ix],[ap(W4,rb[i]) for i in ix]); N=mix(A,coeff)
    eq=[ap(N,sh(p,rho))-ap(W4,p) for i,p in enumerate(rb) if i not in ix]
    Nz=comb((R(1),W4),(rho,N))
    T10=T7+[ij[4],fl[4],ij[5]]
    annihT=ker([r[1:] for r in T10]); assert len(annihT)==2 and not eq
    eq.extend(dot(N[1:],q) for q in annihT)
    rem,=ker([r[1:] for r in T10+[fl[5]]]);eq.append(dot(ij[6][1:],rem))
    S4=jp+cut(rb,[N,Nz,ns(Nz)])
    W3,r3=fit(ij[3],T5,[J(p) for p in S4]+[sh(p,y3) for p in S4])
    S3=cut(S4,[W3]); W2,r2=fit(ij[2],T3,[J(p) for p in S3]+[sh(p,y2) for p in S3])
    S2=cut(S3,[W2]); W1=ij[1]; f1=cut(S2,[W1])[0]
    eq+=r3+r2+[ap(W1,J(p)) for p in S2]+[ap(fl[0],J(f1))]
    if detail:return locals()
    assert len(eq)==12
    return eq
def initial():
    y26,y27=st[10][1],st[11][1]; lam=upper(y26,y27)
    _,_,F,S7=upper(y26,y27,lam)
    U=[r[2] for r in st[13:15]]
    M=[[ap(f,shift(p)) for f in U]+[-ap(f,p) for f in U] for p in S7]
    ids=qr(np.array([[scalar(x) for x in r] for r in M]).T,pivoting=True)[2][:3]
    w=ker([M[i] for i in ids])[0]; rho=w[2]/w[0]
    return [R(dat['d']),R(dat['marks'][0])]+list(map(R,dat['x'][1:]))+[y26,y27,lam,rho,st[15][1],st[16][1]]
if __name__=='__main__':
    v=initial()
    print('initial residual',small(biggest(top(v))),flush=True)
    f,j=jac(top,v)
    ids=cols(j);print('active variables',list(map(int,ids)),flush=True)
    def expand(x):
        w=v[:]
        for i,t in zip(ids,x):w[i]=t
        return w
    fun=lambda x:top(expand(x))
    x=newton(fun,[v[i] for i in ids],4)
    box=krawczyk(fun,x,'1e-133')
    (here/f'chart{tag}.json').write_text(json.dumps(chart_data(),indent=2))
    pickle.dump([ad.dumpx(t) for t in expand(box)],open(here/f'tail{order}.pkl','wb'))
