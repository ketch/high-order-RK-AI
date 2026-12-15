"""Apply the full high-precision tableau in factored form to one or more columns."""
from pathlib import Path
import sys
from math import factorial
from flint import arb as B, arb_mat as M, fmpq as Q, fmpq_mat as QM, ctx
from physical import read, decode, unpack
from export import pool

def V(xs,n):
    return QM([[x**k for k in range(n)] for x in xs])

def scale(m,values):
    return M([[t*v for t in row] for row,v in zip(m.tolist(),values)])

def point(m):
    return M([[a.mid() for a in r] for r in m.tolist()])

class Block:
    def __init__(self,path):
        xs,z,r=read(path.with_suffix(".nodes"))
        self.x=list(map(Q,xs))
        self.z=[unpack(v).mid() for v in z]
        self.rho=[unpack(v).mid() for v in r]
        r,g,self.ids,coeff=read(path.with_suffix(".signed"))
        # Use fixed dyadic representatives of the enclosed real factors.
        self.r=[[v.mid() for v in row] for row in decode(r)]
        n=len(r)
        self.R=M([row+[B(0)]*(n-len(row)) for row in self.r])
        self.G=M(n,n)
        for i,row in enumerate(g):
            for j,v in row: self.G[i,j]+=unpack(v).mid()
        self.coeff=point(M(decode(coeff)))
        self.H=point(self.coeff*M([self.r[j]+[B(0)]*(n-j-1) for j in self.ids]))
        self.Rt=self.R.transpose()
        self.Gt=self.G.transpose()

    def solve(self,rhs,transpose=False):
        # Unit diagonal by construction. Midpoints limit interval dependency
        # during a numerical application of the fixed dyadic factors.
        y=rhs.tolist()
        n=len(y)
        for i in (reversed(range(n)) if transpose else range(n)):
            idx=range(i+1,n) if transpose else range(i)
            for j in idx:
                a=self.r[j][i] if transpose else self.r[i][j]
                if not a.is_zero():
                    for k in range(len(y[i])): y[i][k]-=a*y[j][k]
            y[i]=[v.mid() for v in y[i]]
        return M(y)

    def apply(self,U):
        return self.solve(self.G*(self.R*U))

    def transpose(self,U):
        return self.Rt*(self.Gt*self.solve(U,True))

class Tableau:
    """action(K) returns (A K, b^T K) for a stage-by-column matrix K."""
    def __init__(self,work):
        self.work=Path(work)
        ctx.prec=max(ctx.prec,12288)
        ctx.threads=1
        self.f=Block(self.work/"forward"); self.t=Block(self.work/"adjoint")
        self.marks=pool(); self.existing=[0]+list(range(370,380))
        self.idx=self.existing+list(range(380,409))
        self.X=[1-x for x in self.t.x]
        self.zeta=[]
        for x,r in zip(self.X,self.t.rho):
            pi=Q(1)
            for y in self.marks: pi*=x-y
            self.zeta.append((r/B(pi)).mid() if pi else B(1))
        p=self.marks; lag=V(p,len(p)).inv()
        self.lag0=M(V(p[:11],11).inv())
        self.L=M(V(self.X,len(p))*lag)
        self.W=M(QM([[Q(factorial(i)*factorial(j),factorial(i+j+2)) for j in range(len(p))] for i in range(50)])*lag)
        self.V0=M(V(p[:11],50)); self.V1=M(V(p[11:],50)); self.VX=M(V(self.X,50))
        self.DX=M(V(self.X,49)); self.Dp=M(V(p,49))
        self.omega=M([[a*b for a,b in zip(self.t.z,self.zeta)]])
        self.bmarks=M(QM([[Q(1,j+1) for j in range(len(p))]])*lag)-self.omega*self.L
        self.c=self.f.x+p[11:]+self.X[::-1]

    @classmethod
    def from_archive(cls,archive):
        """Load the portable high-precision factors without a project rebuild."""
        from tempfile import TemporaryDirectory
        from portable import prepare
        # Reproduce the precision of the signed-row assembly.
        with TemporaryDirectory() as tmp:
            with ctx.workprec(8192):
                prepare(Path(archive),Path(tmp))
            return cls(Path(tmp))

    def columns(self,indices):
        """Return high-precision approximations to the chosen columns of A and b."""
        indices=list(indices)
        K=M(len(self.c),len(indices))
        for j,i in enumerate(indices):
            if not 0<=i<len(self.c): raise IndexError(i)
            K[i,j]=1
        return self.action(K)

    def action(self,K):
        rr=K.tolist()
        Uf=scale(M(rr[:380]),self.f.z)
        base=scale(self.f.apply(Uf),[1/z for z in self.f.z]).tolist()
        H=(self.f.H*Uf).tolist()
        beta=M([[B(0)]*K.ncols()]+[[v/(j+1) for v in row] for j,row in enumerate(H)])
        gap=self.lag0*(M([base[i] for i in self.existing])-self.V0*beta)
        for j in range(11):
            for h in range(K.ncols()): beta[j,h]+=gap[j,h]
        extra=(self.V1*beta).tolist()
        D=M([[v*j for v in row] for j,row in enumerate(beta.tolist()) if j])
        src=M([rr[i] for i in self.idx])
        F=src-self.Dp*D
        U=M(rr[409:][::-1])
        G=scale(U-self.DX*D-self.L*F,self.zeta)
        Y=self.VX*beta+scale(self.t.H.transpose()*(self.W*F)+self.t.transpose(G),[1/z for z in self.zeta])
        b=self.bmarks*src+self.omega*U
        return point(M(base+extra+Y.tolist()[::-1])),point(b)

if __name__=="__main__":
    ctx.prec=12288
    ctx.threads=1
    source=Path(sys.argv[1])
    S=Tableau.from_archive(source) if source.is_file() else Tableau(source)
    # Read c back from the ordinary RK map and then use that numerical c in
    # the nonlinear test. The triangular IVP has u'=t, v'=exp(t)*u^2.
    cols=M([[B(1)] for _ in S.c])
    c,b1=S.action(cols)
    cs=[r[0] for r in c.tolist()]
    err=max(abs(x-B(y)) for x,y in zip(cs,S.c))
    assert err<B("1e-650")
    print("Numerical factored tableau, max |A1-c|",err.str(5),flush=True)
    ac,_=S.action(c)
    ac=[r[0] for r in ac.tolist()]
    weights=[B(0) for _ in S.c]
    for i,j in enumerate(S.idx): weights[j]=S.bmarks[0,i]
    weights[409:]=S.omega.tolist()[0][::-1]
    # h^(k+3) and h^(k+5) coefficients with the factorial cleared.
    w=[x*y for x,y in zip(weights,ac)]
    v=[x*y for x,y in zip(w,ac)]
    linear=B(0); nonlinear=B(0)
    for k in range(98):
        linear=max(linear,abs(2*(k+3)*sum(w,B(0))-1))
        if k<96: nonlinear=max(nonlinear,abs(4*(k+5)*sum(v,B(0))-1))
        w=[a*x for a,x in zip(w,cs)]
        v=[a*x for a,x in zip(v,cs)]
    assert max(linear,nonlinear)<B("1e-600")
    print("Largest scaled Taylor residual through order 100, v'=exp(t)u:",linear.str(7))
    print("Largest scaled Taylor residual through order 100, v'=exp(t)u^2:",nonlinear.str(7))
