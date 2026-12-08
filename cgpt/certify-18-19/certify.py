"""Join the halves, isolate the nonlinear condition and compare complete tableaux."""
from halves import *
from visible18 import isolation18
from visible19 import isolation19
from rank16 import defects

def join(p,D,H,L,th):
    c,d=D['c'],D['d']; n=len(H.c);nl=len(L.c)
    rows=[(f,[*r,*([z]*(n-len(r)))]) for o,f,r in H.R if o>=8]
    # Each reflected row acts on the physical polynomial variable c*s.
    fn=[ [v*w for v,w in zip(f,b.pw(c,10))] for f,r in rows]
    wr=[r for f,r in rows];y=[1-c*x for x in reversed(H.c)]
    if p==18:
        co=solve([f[:9] for f in fn],wr)
        m=[[apply(col,inner(basis(10)[j],8)) for j in range(10)] for col in reversed(list(zip(*co)))]
    else:
        # M plus the five flag polynomials is a basis of t P9. The first
        # five rows are represented in M, the last five by the chosen flag.
        duals=[inner(f,8) for f in D['V']]
        Q=[add(D['V'],fit(duals,f[:9])) for f in fn[:5]]+D['ps']
        W=[[f[j] if j<len(f) else z for j in range(1,11)] for f in Q]
        m=[list(row) for row in reversed(list(zip(*solve(W,wr))))]
    xx=[d*x for x in D['x']];start=nl-len(xx)
    # Reversal sends reflected 4',5' to positions n-4,n-5.
    a,b0=n-4,n-5
    if p==19:
        m[a],m[b0]=add([m[a],m[b0]],[1,-th/(1-th)]),[u/(1-th) for u in m[b0]]
    RA=[r[:] for r in H.A]
    if p==19:
        RA[4]=[(1-th)*u+th*v for u,v in zip(RA[4],RA[3]+[z])]
        for r in RA[5:]:r[3],r[4]=r[3]-th*r[4]/(1-th),r[4]/(1-th)
    A2=[[c*RA[n-1-j][n-1-i] for j in range(i)] for i in range(n)]
    AL=[[d*v for v in r] for r in L.A]
    if p==18:
        nd=[z]+xx;inds=[0]+list(range(start,nl));l=len(nd)
        V=list(zip(*[b.pw(x,l-1) for x in nd]))
        co=solve(V,[[r[k+1]-cy*r[k] for cy,r in zip(y,m)] for k in range(l)])
        rho=[[u/(x-cy) for u,x in zip(col,nd)] for col,cy in zip(zip(*co),y)]
        eta=[r[0]-sum(v,z) for r,v in zip(m,rho)]
        tar=[[r[k+1]/(k+1)-sum((w*s[k] for w,s in zip(ar,m)),z) for r,ar in zip(m,A2)] for k in range(l)]
        lam=list(zip(*solve(V,tar)))
        bw=square(V,[one/(k+1)-sum((r[k] for r in m),z) for k in range(l)])
        bw=[u+sum(v,z) for u,v in zip(bw,zip(*rho))]
    else:
        inds=list(range(start,nl));rho=[];eta=[];lam=[]
        for i,(cy,r,ar) in enumerate(zip(y,m,A2)):
            ps=[b.pw(x,10)[1:] for x in xx+[cy]]
            w=fit(ps,r)
            assert all(val(apply(col,w)-u).has0() for col,u in zip(zip(*ps),r))
            rho.append(w[:-1]);eta.append(w[-1])
            v=[r[k+1]/(k+2)-sum((w*s[k] for w,s in zip(ar,m)),z) for k in range(9)]
            lw=fit([q[:9] for q in ps[:-1]],v);lam.append(lw)
            assert val(apply(lw,D['s'])).has0()
        bw=[sum(v,z) for v in zip(*rho)]
    def expand(r):
        s=[z]*nl
        for j,u in zip(inds,r):s[j]=u
        return s
    bw=expand(bw)+eta;rho=list(map(expand,rho));lam=list(map(expand,lam))
    if p==19:bw[0]=1-sum(bw[1:],z)
    A=AL[:]
    for i,(cy,ar,eta_i) in enumerate(zip(y,A2,eta)):
        row=[(lam[i][j]+sum((w*r[j] for w,r in zip(ar,rho)),z)-sum((rho[i][l]*AL[l][j] for l in range(j+1,nl)),z))/eta_i for j in range(nl)]
        tail=[w*e/eta_i for w,e in zip(ar,eta)]
        if p==19:row[0]=cy-sum(row[1:]+tail,z)
        A.append(row+tail)
    return A,bw

def run(p):
    ref,weights,nodes,u,hidden=table(p)
    D=(isolation18 if p==18 else isolation19)();L=left(D,p,hidden[0])
    H=right(D,p,hidden[-1],ref,nodes,weights)
    rank_at_least(defects(L,5),5)
    k,rank=(8,13) if p==18 else (9,16)
    rank_at_least(defects(L,k),rank)
    rank_at_least([f[:9] for o,f,r in H.R if o>=8][:9],9)
    print('Defect ranks at least 5 and',rank,'and reflected degree-eight rank 9 verified.',flush=True)
    # At the equal-node pair, the two masses and the two mass-weighted defects
    # transform by the same inverse mixing. Everything else is invariant.
    if p==19:
        A,bw=join(p,D,H,L,z)
        nl=len(L.c);N=len(bw);i,j=N-4,N-5
        # Recover weighted right defect from the action of the same row on
        # the polynomial interpolating the left live values.
        T=[z]+square([b.pw(D['d']*x,5)[1:] for x in D['x']],D['s'])
        rs=[(f,r+[z]*(len(H.c)-len(r))) for o,f,r in H.R if o>=8]
        fn=[[v*w for v,w in zip(f,b.pw(D['c'],8))] for f,r in rs]
        duals=[inner(f,8) for f in D['V']]
        Q=[add(D['V'],fit(duals,f[:9])) for f in fn[:5]]+D['ps']
        mat=[[f[k] if k<len(f) else z for k in range(1,11)] for f in Q]
        co=solve(mat,[r for f,r in rs])
        hh=[bw[k]*b.ev(T,1-D['c']*H.c[N-1-k])-apply(v,T[1:]) for k,v in enumerate(reversed(list(zip(*co))),nl)]
        s0=sum((b*x*x for b,x in zip(bw[nl-5:nl],D['s'])),z)+sum((v*v/bw[k] for k,v in enumerate(hh,nl) if k not in (i,j)),z)
        w0,w1=bw[i],bw[j];h0,h1=hh[i-nl],hh[j-nl]
        # Set U=theta/(1-theta). Clearing the first mixed weight cancels U^2.
        E=s0+h1*h1/w1
        U=-(E*w0+h0*h0)/(w0*h1*h1/w1-w1*E-2*h0*h1)
        th=U/(1+U)
        assert not (w0-U*w1).has0()
        gram=s0+(h0-U*h1)*(h0-U*h1)/(w0-U*w1)+(1+U)*h1*h1/w1
        assert gram.has0()
        print('Exact tree correction; theta =',show(th),'distance from stored parameter',ten((th-hidden[-1][-1]).mag()))
    else:th=z
    A,bw=join(p,D,H,L,th)
    worst=F(0);ns=len(bw)
    for r,refrow in zip(A+[bw],ref+[weights]):
        assert len(r)==len(refrow)
        for a0,a1 in zip(r,refrow):worst=max(worst,F((a0-iv(a1)).mag(),1<<P)/max(1,abs(a1)))
    print('All',ns*(ns+1)//2,'coefficients; maximum scaled distance',float(worst),flush=True)
    c=[sum(r,z) for r in A];delta=(p+1)*sum((a*b.pw(x,p)[p] for a,x in zip(bw,c)),z)-1
    print('Next bush',show(delta),flush=True);assert not delta.has0()
    assert worst<F(1,10**40)
    return A,bw
if __name__=='__main__':run(int(sys.argv[1]))
