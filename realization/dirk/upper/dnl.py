"""Diagonally implicit methods for nonlinear problems from the sequences of dsearch.py / ddp.py.  python3 dnl.py PMIN PMAX TREES
The classes and the last steps (reused evaluations, shared interpolation nodes) are those of ../../nonlinear/build/nl.py; here a stage may have a diagonal entry (Lemma 2)."""
from dsearch import *
import nl; from nl import finish_dense,finish_second,Fail as NFail
import core
class DNL(nl.NL):
    def stage(s,x,o,nu,mp=None,kappa=0):
        if not kappa: return super().stage(x,o,nu,mp)
        Gt,R,V=s.table(o-1); g=mul(nl.solve_left(Gt,(nu[1:o+1]*IV[1:o+1]-kappa*nu[:o])%P)[None,:],R)[0]; t=(x*nu[:o]-nu[1:o+1])%P; m=np.zeros(s.cap,dtype=DT); v=o+1
        if t.any():
            Gt,R,V=s.table(o-1,s.q+1); mp=mul(nl.solve_left(Gt,t)[None,:],R)[0]
            for u in np.nonzero(mp)[0]:
                if (s.c[u]-x)%P==0: raise NFail("node used")
                m[u]=int(mp[u])*inv(s.c[u]-x)%P; v=min(v,s.val[u])
        z=(int(nu[0])+sum(int(m[u])*s.z[u] for u in np.nonzero(m)[0]))%P; zs=1
        if s.linear: zs,z=z,1
        if z==0: raise NFail("z=0")
        n=s.n; s.A[n]=(g+mul(m[None,:],s.A)[0]-kappa*m)%P*inv(z)%P; assert not s.A[n,n:].any(); s.A[n,n]=kappa
        s.c.append(int(x)); s.z.append(zs); assert (sum(int(s.A[n,u])*s.z[u] for u in range(n+1))-x*zs)%P==0 and (s.linear or 2*v>=o+1)
        r=(-m)%P; r[n]=z; s.val.append(v); s.rows.append((o,nu[:o+1].copy(),r,v)); s.n+=1; return r
    def run(s,hist):
        for m in hist:
            if m[0] not in ('S','C','H'): super().run([m]); continue
            K=max(s.UR); lo=min(j for j in s.UG if len(s.UG[j])); lo=max(lo,s.q) if s.q>0 else lo
            for R2,G2,mm,_,d in dmoves(s.UR,s.UG,lo,K,s.rnd,tuple(s.c),max(s.q,1)):
                if mm==m: break
            else: raise NFail("move %s"%(m,))
            prev=None
            for x,kap,o,nu in d: prev=s.stage(x,o,nu,(-prev)%P if prev is not None and m[0]=='H' else None,kap)
            s.UR,s.UG=R2,G2
def first_part(plan,seed,cap=700):
    s=DNL(cap,seed); good=[0]
    for q,K,seq,m in plan:
        s.spaces(q,K); s.run(seq[:-1]); assert len(s.UR[K])==seq[-1][2]; good=[0]+finish_dense(s,K,m)
    return s,good
def second_part(e,seq,I,cap=400):
    def f(psi,seed,nodes):
        s=DNL(cap,seed); s.linear=True; s.q=-1; s.UR={j:null(s.table(j)[0]) for j in range(0,e+2)}; s.UG=dict(s.UR); s.first_node=(1-nodes[-1])%P
        if e:
            full=s.UR.pop(e+1); s.UG=dict(s.UR); s.run(seq[:-1]); s.UR[e+1]=null(s.table(e+1)[0]); s.UG=dict(s.UR); r=finish_second(s,e,psi(2*e+3),I)
        else: r=np.array([psi(1)[0]],dtype=DT)
        return s.matrix(),s.c,s.z,r,e
    return f
def plans(n,T,D):
    out=[]
    for q,K in D[str(n)][2]:
        if q==1 and K==1: out.append((1,1,[('F',1,1)],0)); continue
        m=D[str(K+1)][1]; r=D[str(q)][1] if q>1 else 0; out.append((q,K,T[q,r,K]['seq'],m))
    return out
def endpoint(s,n,good,I,second,seed):
    """nl.endpoint (Theorem E of ../../nonlinear/build/NOTES.md) for a lower triangular second block: the row G_a is formed before the stage a, since A2[a,a] may be nonzero"""
    from nl import lagrange,polyfrom,polyint01,reflect,linear_coefficients
    rnd=random.Random(seed); g=n+1-I; assert len(good)<=g; N=s.n; cap=N+g-len(good); beta=np.zeros((n+1,cap),dtype=DT); beta[1:,:N]=s.dense(n-1)*IV[1:n+1,None]%P
    xs=[int(s.c[i]) for i in good]; A1=np.zeros((cap,cap),dtype=DT); A1[:N,:N]=s.matrix(); ev=lambda x:mul(powers(x,n+1)[None,:],beta)[0]; assert xs[0]==0
    L=lagrange(xs); dY=[(A1[i]-ev(x))%P for i,x in zip(good,xs)]                           # the predictor is changed such that Y(x_i) = U_i for the stages that are used again
    for j in range(1,len(xs)):
        for d,c in enumerate(L[j]): beta[d]=(beta[d]+c*dY[j])%P
    for i,x in zip(good,xs): assert ((ev(x)-A1[i])%P==0).all()
    idx=list(good); k=N
    while len(xs)<g:
        x=rnd.randrange(2,P)
        if x not in xs: A1[k]=ev(x); xs.append(x); idx.append(k); k+=1
    pi=polyfrom(xs); rp=reflect(pi); At,ct,zt,rho,e=second(lambda m:np.array([polyint01(rp,[0]*d+[1]) for d in range(m)],dtype=DT),seed,xs)
    n2=len(At); T=cap+n2; assert n+e+2<=2*n+2; Bt=linear_coefficients(At,ct,zt,e); b2=np.array(zt[::-1],dtype=DT); x2=[(1-int(c))%P for c in ct][::-1]; A2=At.T[::-1,::-1].copy(); rho=rho[:n2][::-1].copy()
    if any((r==0)!=(x in xs) for r,x in zip(rho,x2)): raise NFail("rho_s = 0")
    val=lambda q,x:sum(c*pow(x,i,P) for i,c in enumerate(q))%P; z=[int(r)*inv(val(pi,x))%P if r else 1 for r,x in zip(rho,x2)]
    M=np.zeros((T,T),dtype=DT); M[:cap,:cap]=A1; bt=np.zeros((n+1,T),dtype=DT); bt[:,:cap]=beta; dbt=bt[1:]*np.arange(1,n+1)[:,None]%P; L=lagrange(xs); F=[]
    for j,x in zip(idx,xs): r=(-mul(powers(x,n)[None,:],dbt)[0])%P; r[j]=(r[j]+1)%P; F.append(r)
    F=np.array(F); lam=[[(comb(d,k)*(-1)**k)%P for k in range(d+1)] for d in range(e+1)]; Yj=np.zeros((n2,g),dtype=DT)
    for j in range(g):
        Jl=[0]+[c*int(IV[i+1])%P for i,c in enumerate(L[j])]; Yj[:,j]=mul(np.array([[polyint01(lam[d],Jl) for d in range(e+1)]],dtype=DT),Bt)[0][::-1]
    Gr=np.zeros((n2,T),dtype=DT)
    for a in range(n2):
        r=(-mul(powers(x2[a],n)[None,:],dbt)[0])%P; r[cap+a]=(r[cap+a]+1)%P; lx=np.array([[val(l,x2[a]) for l in L]],dtype=DT); Gr[a]=z[a]*((r-mul(lx,F)[0])%P)%P
        zh=(mul(Yj[a:a+1],F)[0]+mul(A2[a:a+1],Gr)[0])%P; M[cap+a]=(mul(powers(x2[a],n+1)[None,:],bt)[0]+zh*inv(z[a]))%P
        assert not M[cap+a,cap+a+1:].any() and M[cap+a,cap+a]==A2[a,a] and sum(map(int,M[cap+a]))%P==x2[a]
    b=(mul(powers(1,n+1)[None,:],bt)[0]+mul(np.array([[polyint01(l,[1]) for l in L]],dtype=DT),F)[0]+mul(b2[None,:],Gr)[0])%P
    return M,b,n+e+2
def attempt(f,seeds):
    bad={}
    for sd in seeds:
        try: return f(sd),sd
        except (NFail,core.Fail) as x: bad[str(x)]=bad.get(str(x),0)+1
    return None,bad
def method(p,T,D,seeds=range(1,40)):
    best=None
    for n in range((p-1)//2,min((p-1)//2+3,p-2)+1):
        e=p-n-2
        if e<0 or e>n or str(n) not in D or (e and (0,0,e) not in T): continue
        pl=plans(n,T,D); r,sd=attempt(lambda x:first_part(pl,x),seeds)
        if r is None: print("   dense",n,sd); continue
        s,good=r; assert s.n==D[str(n)][0],(s.n,D[str(n)]); seq=T[0,0,e]['seq'] if e else []; w=seq[-1][2] if e else 0
        for I in range(max((w-1)//2,0),-1,-1):
            if n+1-I<len(good): continue
            tot=s.n+n+1-I-len(good)+(T[0,0,e]['added']+1 if e else 1)
            if best and tot>=best[0]: break
            r,sd2=attempt(lambda x:endpoint(s,n,good,I,second_part(e,seq,I),x),seeds)
            if r: A,b,pp=r; assert pp==p and len(A)==tot; best=(tot,A,b,dict(n=n,e=e,dense=s.n,pool=n+1-I-len(good),I=I,second=tot-s.n-(n+1-I-len(good)))); break
            print("   endpoint",n,e,I,sd2)
    return best
if __name__=="__main__":
    from ddp import load; T=load(); D=json.load(open('ddense_plans.json')); tr=int(sys.argv[3])
    for p in range(int(sys.argv[1]),int(sys.argv[2])+1):
        n,A,b,info=method(p,T,D); o=series_order(A,b,p); t=tree_failures(A,b,min(p+1,tr)); assert o==p and not any(t[:p]) and (len(t)<=p or t[p])
        print("p %d stages %d implicit %d %s series order %d, trees to order %d, violated at p+1: %s"%(p,n,(np.diag(A)!=0).sum(),info,o,len(t),t[p] if len(t)>p else None),flush=True)
