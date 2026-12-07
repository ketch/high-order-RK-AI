"""Tests of the lemmas of NOTES.md.  python3 tests.py"""
from sdirk import *
def special_point(kmax,g):
    """Lemma 4: u_{k,j} = t^j - g j^2 t^{j-1} + c_{k,j} (c_{k,1} = 0). Checks every claim of the proof: projection, eigenvalues, dim S = 2 dim Y, and the statement on (t-x)1"""
    rnd=random.Random(5)
    def u(k,j,c): v=np.zeros(k+1,dtype=DT); v[j]=1; v[j-1]=(v[j-1]-g*j*j)%P; v[0]=(v[0]+c)%P; return v
    De=lambda k:[j for j in range(1,k+1) if (j-k)%2==0]; cs={(k,j):(0 if j==1 else rnd.randrange(P)) for k in range(1,kmax+2) for j in De(k)}
    for k in range(1,kmax+1):
        Y=np.array([u(k,j,cs[k,j]) for j in De(k)]); W1=np.array([u(k+1,j,cs[k+1,j]) for j in De(k+1)]+[np.eye(1,k+2,dtype=DT)[0]]); a=len(Y); assert a==(k+1)//2
        F=np.concatenate([pad(Y,k+2),W1]); assert rank(F)==k+2
        co=lambda V:np.array([solve_left(F,v)[:a] for v in V]); AT,CT=co(Jop(Y)),co(top(Y))         # rows: images of u_j in terms of the u_i, modulo W'
        assert not np.triu(AT,1).any() and not np.triu(CT,1).any() and (np.diag(AT)==g).all() and [int(x) for x in np.diag(CT)]==[(2*j+1)*g%P for j in De(k)]
        for i in range(a,0,-1): x=(2*De(k)[i-1]+1)*g%P; S=Sx(Y[:i],x,g); assert rank(S)==2*i
        x=rnd.randrange(P); S=Sx(Y,x,g); assert rank(S)==2*a
        if k>=2: v=np.zeros((1,k+2),dtype=DT); v[0,0]=-x%P; v[0,1]=1; assert rank(np.concatenate([S,v]))==2*a+1
    print("special point: all claims hold for k <=",kmax)
def lives(A,k):
    """for each stage the orders j <= k at which it is useful (pivot of E_j, not of F_j)"""
    n=len(A); out=[[] for _ in range(n)]
    for j,(R,piv) in enumerate(stacked(A,k)):
        X=R[:,:n]; E=set(rref(X)[1]); N=null(R[:,n:].T) if len(R) else np.zeros((0,0)); F=set(rref(mul(N,X))[1]) if len(N) else set()      # combinations with polynomial zero
        for s in E-F: out[s].append(j)
    return out
def check_lives():
    from dbuild import linear_system,sequences,attempt as at
    T=sequences(); 
    for K in (4,6,8,10):
        s,_=at(lambda sd:linear_system(K,T[0,K]['seq'],sd)); A=s.matrix(); L=lives(A,K); d=np.diag(A); assert all(l==list(range(l[0],l[-1]+1)) for l in L if l)
        m=[len(l) for l in L]; assert all(x<=2 for x,y in zip(m,d) if y) and sum(m)==(K+1)*(K+2)//2; print("DIRK system K=%d, %d stages: orders at which a stage is useful: implicit"%(K,len(A)),[x for x,y in zip(m,d) if y],"explicit",[x for x,y in zip(m,d) if not y])
    for mode in ('rational','optimal'):
        s,_=attempt(lambda sd:build(7,inv(3),sd,mode)); m=[len(l) for l in lives(s.matrix(),7)]; assert max(m)<=2 and sum(m)==36; print("SDIRK",mode,"K=7:",m)
def replace_implicit():
    """Lemma 8: every implicit stage replaced by two explicit ones with new nodes"""
    from dbuild import run,initial,new_node,sequences,attempt as at
    import dbuild; T=sequences()
    for K in (3,4,6,8,10):
        def f(sd):
            s=Sys(200,sd); s.first(0); UR,UG,_=initial(0,K,0,s.rnd); rec=[]; st=s.stage
            s.stage=lambda x,kap,o,nu,mp=None:(rec.append((x,kap,o,np.array(nu[:o+1]))),st(x,kap,o,nu,mp))[1]
            UR,UG=run(s,UR,UG,T[0,K]['seq'],K)
            while len(UR[K]): nu=rvec(s.rnd,K+1); s.stage(new_node(s),0,K,nu); UR=dbuild.apply(UR,K,nu)
            e=Sys(200,sd); e.first(0); imp=0; old=set()
            for x,kap,o,nu in rec:
                if kap: imp+=1; e.stage(new_node(e),0,o-1,nu[:o]); e.stage(new_node(e),0,o,nu)
                else: e.stage(x,0,o,nu)
            return s,e,imp
        (s,e,imp),_=at(f); pr=profile(e.matrix(),K); assert all(a for _,a in pr) and e.n==s.n+imp and not np.diag(e.matrix()).any(); print("K=%d: DIRK %d stages (%d implicit) -> explicit %d stages, admissible at K"%(K,s.n,imp,e.n))
def controls():
    """a changed entry destroys the order; the limits of the nonlinear theorems are sharp for the construction"""
    from nonlin import dense_sdirk,endpoint
    g=inv(5); s,_=attempt(lambda sd:dense_sdirk([1],g,sd,'optimal')); At=build(2,g,3,'optimal').matrix(); A,b,p=endpoint(s,2,g,At,2,1); assert series_order(A,b,p)==p==6
    B=A.copy(); B[-1,2]=(B[-1,2]+1)%P; B[-1,1]=(B[-1,1]-1)%P; print("order",p,"; after a change of two entries:",series_order(B,b,p)," failing trees",tree_failures(B,b,6))
    s,_=attempt(lambda sd:dense_sdirk([1],g,sd,'optimal')); At=build(3,g,3,'optimal').matrix()
    import nonlin,inspect; src=inspect.getsource(nonlin.endpoint).replace("assert 0<=e<=n; ",""); ns=dict(vars(nonlin)); exec(src,ns); A,b,p=ns['endpoint'](s,2,g,At,3,1); print("e = n+1 = 3: nominal order",p,"actual order",series_order(A,b,p),"linear order",linear_order(A,b,p))
if __name__=="__main__":
    special_point(24,inv(7)); check_lives(); replace_implicit(); controls()
