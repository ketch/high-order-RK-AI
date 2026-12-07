"""Every intermediate statement of NOTES.md Sections 2-5 that makes sense, tested on (a) the relaxed 14-dimensional solution of Section 8,
(b) exact methods (6,7),(8,11),(10,15) modulo a 61-bit prime and Cat(6,7) points at 90 digits, with their reflections.
Uses only the arithmetic (Mod, MP, elim, data) of realization/checks/lib.py.  C is a full matrix here, so it may have Jordan blocks.
usage (from this directory): python3 steps.py relaxed | methods"""
import sys, itertools
sys.path.insert(0,'..'); sys.path.insert(0,'../../cat10_theory')
from fractions import Fraction as Q
from lib import *
def mv(K,M,x): return [K.red(sum((r[j]*x[j] for j in range(len(x))),K.conv(0))) for r in M]
def vm(K,x,M): return [K.red(sum((x[i]*M[i][j] for i in range(len(x))),K.conv(0))) for j in range(len(M[0]))]
def dot(K,x,y): return K.red(sum((u*v for u,v in zip(x,y)),K.conv(0)))
def padd(K,p,q,f=1): n=max(len(p),len(q)); z=K.conv(0); return [K.red((p[i] if i<len(p) else z)+f*(q[i] if i<len(q) else z)) for i in range(n)]
def pmul(K,p,q):
    r=[K.conv(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]=K.red(r[i+j]+x*y)
    return r
def refl(K,p):
    r=[K.conv(0)]
    for co in reversed(p): r=padd(K,pmul(K,r,[K.conv(1),K.conv(-1)]),[co])
    return r
def intg(K,p): return K.red(sum((x*K.conv(Q(1,i+1)) for i,x in enumerate(p)),K.conv(0)))
def J(K,p): return [K.conv(0)]+[K.red(x*K.conv(Q(1,i+1))) for i,x in enumerate(p)]
def null(K,rows,n):
    """basis of {x: rows x = 0}"""
    M=[list(r)+[K.conv(0)]*0 for r in rows]; aug=[[r[i] for r in M]+[K.conv(int(i==j)) for j in range(n)] for i in range(n)]
    m=len(M); a,b=elim(K,aug,[range(m),range(m,m+n)]) if m else (None,[r for r in aug]); return [r[m:] for r in b]
class Datum:
    def __init__(D,K,A,C,eta,b,kmax=5):
        D.K,D.A,D.C,D.eta,D.b,D.s=K,A,C,eta,b,len(A); s=D.s; z=K.conv(0)
        D.node=[C[i][i] for i in range(s)]; D.kmax=kmax
        assert all(K.iszero(A[i][j]) for i in range(s) for j in range(i,s)) and all(K.iszero(C[i][j]) for i in range(s) for j in range(i+1,s)),'triangular'
        assert all(K.iszero(x-y) for x,y in zip(mv(K,A,eta),mv(K,C,eta))),'A eta = C eta'; assert not K.iszero(eta[0])
        cur=[list(eta)+[K.conv(1)]+[z]*kmax]; D.S=[cur]
        for k in range(kmax):
            new=list(cur)
            for r in cur:
                v,f=r[:s],r[s:]; new+=[mv(K,A,v)+J(K,f)[:kmax+1], mv(K,C,v)+[z]+f[:kmax]]
            cur=basis(K,new); D.S.append(cur)
        st,po=range(s),range(s,s+kmax+1); D.E=[];D.F=[];D.sep=[]
        for B in D.S:
            a,n=elim(K,B,[st,po]); D.E.append([r[:s] for r in a]); D.sep.append(not n)
            D.F.append([r[:s] for r in elim(K,B,[po,st])[1]])
        cur=basis(K,[mv(K,C,eta)])
        while True:
            new=basis(K,cur+[mv(K,A,v) for v in cur]+[mv(K,C,v) for v in cur])
            if len(new)==len(cur): break
            cur=new
        D.irr=len(cur)==s-1
    def dims(D): return [len(x) for x in D.E],[len(x) for x in D.F]
    def mom(D,u,n=4):                                # u C^k eta, k=1..n (u on all stages)
        x=D.eta; out=[]
        for k in range(n): x=mv(D.K,D.C,x); out.append(dot(D.K,u,x))
        return out
    def lemma2(D):                                   # restriction of F_r to stages 2..r is onto
        return all(rank(D.K,[v[1:r] for v in D.F[r]])==r-1 for r in range(2,min(D.s,D.kmax)+1))
    def R(D,j,r):                                    # rows on stages 2..r killing F_j
        n=null(D.K,[v[1:r] for v in D.F[j]],r-1); return [[D.K.conv(0)]+x+[D.K.conv(0)]*(D.s-r) for x in n]
    def reflected(D):
        K,s=D.K,D.s; rv=range(s-1,-1,-1); one=K.conv(1)
        return Datum(K,[[D.A[j][i] for j in rv] for i in rv],[[K.red((one if i==j else 0)-D.C[j][i]) for j in rv] for i in rv],[D.b[i] for i in rv],[D.eta[i] for i in rv],D.kmax)
def D1(D): K=D.K; bA,bC=vm(K,D.b,D.A),vm(K,D.b,D.C); return all(K.iszero(x-y+z) for x,y,z in zip(bA,D.b,bC))
def words512(D,p):
    """all words through length p-1 on eta; pairs A eta = C eta counted once"""
    K=D.K; lev=[(D.eta,K.conv(1))]; n=0; worst=0
    for k in range(p):
        for v,l in lev: n+=1; worst=max(worst,K.size(K.red(dot(K,D.b,v)-l*K.conv(Q(1,k+1)))))
        new=[]
        for v,l in lev:
            if k: new.append((mv(K,D.A,v),K.red(l*K.conv(Q(1,k+1)))))
            new.append((mv(K,D.C,v),l))
        lev=new
    assert n==2**(p-1); return worst
def same(K,B1,B2): return len(B1)==len(B2)==rank(K,B1+B2)
def opening(D):
    """Lemmas 3, 4 from the definitions: returns (type, G basis as polynomials) ; asserts that G is in the list"""
    K=D.K; f=[len(x) for x in D.F]; assert f[1:5]==[0,1,2,3] and D.irr
    (u,),(p,)=D.R(4,5),D.R(3,4); m,sg=D.mom(u),D.mom(p,3); R6=D.R(4,6); assert len(R6)==2
    G=[[K.conv(0)]+x for x in null(K,[D.mom(r) for r in R6],4)]
    c,a=D.node[4],D.node[5]; z,o=K.conv(0),K.conv(1)
    if all(not K.iszero(x) for x in m) and all(K.iszero(m[k+1]-c*m[k]) for k in range(3)):
        assert K.iszero(D.node[3]-c) and not K.iszero(c)
        assert all(K.iszero(sg[k]*K.conv(k+2)*c*K.conv(Q(1,1))-sg[k+1]*K.conv(k+3)) for k in range(2))
        phi=pmul(K,pmul(K,[z,o],[-c,o]),[-c,K.conv(2)]); Phi=pmul(K,pmul(K,[z,z,o],[-c,o]),[-c,o]); Psi=pmul(K,phi,[-a,o])
        assert same(K,basis(K,G),basis(K,[Phi,Psi])); return 'G1',[Phi,Psi],(c,a)
    for nm,ex in (('G2',(3,4)),('G3',(2,3)),('G4',(2,3,4)),('G5',(1,2,3))):
        M=[[o if i==k else z for i in range(5)] for k in ex]
        if same(K,basis(K,G),M): return nm,M,None
    raise AssertionError('G not in the list')
def support_low(D,k):
    """element of S_k whose vector vanishes on the first r stages, r maximal: (first nonzero stage, vector, polynomial)"""
    K=D.K; s=D.s
    for r in range(s,-1,-1):
        comb=null(K,[[w[i] for w in D.S[k]] for i in range(r)],len(D.S[k])) if r else [[K.conv(1)]+[K.conv(0)]*(len(D.S[k])-1)]
        vs=[[K.red(sum((x*w[i] for x,w in zip(co,D.S[k])),K.conv(0))) for i in range(s+D.kmax+1)] for co in comb]
        vs=[v for v in vs if not all(K.iszero(x) for x in v[:s])]
        if vs: return r+1,vs[0][:s],vs[0][s:],len(vs)
def report(nm,D,p):
    K=D.K; res=words512(D,p); e,f=D.dims(); d1=D1(D)
    print(f'{nm}: p={p} s={D.s} residual {mp.nstr(mp.mpf(res),3)} ({2**(p-1)} conditions) D(1) {d1} irreducible {D.irr} E {e} F {f} separated {D.sep} Lemma2 {D.lemma2() if D.irr else None}',flush=True)
    R=None
    if d1:
        R=D.reflected(); e2,f2=R.dims(); print(f'   reflection: irreducible {R.irr} E {e2} F {f2} separated {R.sep} Lemma2 {R.lemma2() if R.irr else None}')
        for k in range(min(p-1,D.kmax)+1):             # F'_k kills E_{p-1-k}, F_k kills T_{p-1-k}
            l=p-1-k
            if l<=D.kmax: assert all(K.iszero(dot(K,r[::-1],x)) for r in R.F[k] for x in D.E[l]) and all(K.iszero(dot(K,r[::-1],x)) for r in R.E[l] for x in D.F[k])
    return R
def cut(D,R):
    """Section 5 at order 10 for whatever supports occur. Right half uses the reflection's opening, left half the point's opening."""
    K=D.K; s=D.s; z=K.iszero
    r,x,g,_=support_low(D,4); r2,v,om_s,_=support_low(R,4); v=v[::-1]; last=s+1-r2; om=refl(K,om_s)   # om as polynomial in t
    print(f'   row v in T_4 supported on 1..{last}; column x in E_4 supported on {r}..{s}; clean cut: {last<r}')
    assert z(g[0]) and not all(z(c_) for c_ in g) and z(intg(K,[om[0]]+om[1:])*0) and z(sum(om,K.conv(0))) and not all(z(c_) for c_ in om)
    print('   <om g> =',mp.nstr(intg(K,pmul(K,om,g)),3) if isinstance(K,MP) else intg(K,pmul(K,om,g)),' <t om g> zero:',z(intg(K,pmul(K,[0,1],pmul(K,om,g)))))
    def half(nm,P,w,far,w_s,other):                   # P: datum whose opening is used; w: weight (in P's own variable) of an element on P-stages 1..far
        f=[len(q) for q in P.F]
        if f[4]!=3: print(f'   {nm}: dim F_4 = {f[4]}, Lemmas 3,4 do not apply'); return
        ty,G,par=opening(P); print(f'   {nm}: opening type {ty}',[mp.nstr(q,12) if isinstance(K,MP) else q for q in (par or ())],f', partner supported on stages 1..{far}')
        if far>7: print('      partner reaches beyond stage 7: the statements of Section 5 for this half do not apply'); 
        else:
            c7=P.node[6]; J0=all(z(intg(K,pmul(K,w,J(K,h)))) for h in G); J1=all(z(intg(K,pmul(K,pmul(K,[-c7,K.conv(1)],w),h))) for h in G)
            print('      <om J h>=0:',J0,' <(t-c7) om h>=0:',J1); assert J0 and J1
            if ty=='G1':
                c,a=par; I_=[intg(K,pmul(K,pmul(K,pmul(K,[-a,K.conv(1)],[-c,K.conv(1)]),[K.conv(0)]*k+[K.conv(1)]),w)) for k in (1,2,3)]
                II=[intg(K,pmul(K,w,G[0])),intg(K,pmul(K,[0,K.conv(1)],pmul(K,w,G[0])))]
                print('      (I):',all(map(z,I_)),' (II):',all(map(z,II)),' c_7=c_6:',z(P.node[6]-P.node[5]),' C[7,6] =',mp.nstr(P.C[6][5],8) if isinstance(K,MP) else P.C[6][5])
        inG=rank(K,basis(K,G)+[(other+[K.conv(0)]*6)[:5]])==len(G); print(f'      weight of the element on the far side lies in G: {inG}')
    half('left half (point)',D,om,last,None,g); half('right half (reflection)',R,refl(K,g),s+1-r,None,om_s)
if __name__=='__main__':
    if sys.argv[1]=='relaxed':
        import relaxed_module as rm; mp.mp.dps=60
        for c0,a0 in (('0.868610764154697','0.525299819984192'),('0.282286948518092','3.56894479243441')):
            c0,a0=mp.mpf(c0),mp.mpf(a0); Ph,Ps=rm.spaces(c0,a0); y0=-rm.I(rm.pmul(rm.refl(Ph),rm.J(Ps)))/rm.I(rm.pmul(rm.refl(Ph),rm.J(Ph)))
            c,a,y=mp.findroot(rm.eqs,(c0,a0,y0),tol=1e-90,maxsteps=50); A,C,one,b,w=rm.build(c,a,y); n=14; K=MP('1e-30'); re=lambda q:mp.re(q)
            assert max(abs(mp.im(q)) for M in (A,C,one,b) for q in M)<1e-40
            cl=lambda q: re(q) if abs(q)>mp.mpf('1e-45') else mp.mpf(0)
            D=Datum(K,[[cl(A[i,j]) for j in range(n)] for i in range(n)],[[cl(C[i,j]) for j in range(n)] for i in range(n)],[cl(one[i]) for i in range(n)],[cl(b[i]) for i in range(n)])
            R=report(f'relaxed c={mp.nstr(c,8)}',D,10); cut(D,R)
            # semisimplicity: minimal polynomial of C: rank of C-x for each repeated node
            for x in sorted(set(round(float(q),9) for q in D.node)):
                idx=[i for i in range(n) if abs(D.node[i]-x)<1e-8]; xx=D.node[idx[0]]
                nul=n-rank(K,[[C_-(xx if i==j else 0) for j,C_ in enumerate(r)] for i,r in enumerate(D.C)])
                if len(idx)>1: print(f'   node {x}: stages {[i+1 for i in idx]}, algebraic {len(idx)}, geometric multiplicity {nul}')
    else:
        dg=lambda K,A:[[K.red(sum((K.conv(q) for q in A[i]),K.conv(0))) if i==j else K.conv(0) for j in range(len(A))] for i in range(len(A))]
        mk=lambda K,A,b:Datum(K,[[K.conv(q) for q in r] for r in A],dg(K,A),[K.conv(1)]*len(A),[K.conv(q) for q in b])
        P=2**61-1; report('Butcher(6,7)',mk(Mod(P),*butcher67()),6)
        while True:
            P-=2
            if P%4==3 and mp.libmp.isprime(P) and sqrt_mod(21,P): break
        K=Mod(P); A,b=cooper_verner(sqrt_mod(21,P),lambda n,d:K.conv(Q(n,d))); D=mk(K,A,b); R=report('Cooper-Verner(8,11)',D,8)
        P,A,b=stepanov_mod('../../../data/stepanov15_order10.txt'); D=mk(Mod(P),A,b); R=report('Stepanov(10,15) mod P',D,10); cut(D,R); print('  the reflected method:'); cut(R,D)
        mp.mp.dps=95
        for i in range(3):
            A,b=load(f'../points/cat6_7_{i}.txt',7); report(f'cat6_7_{i}',mk(MP('1e-50'),A,b),6)
        # order 8, 11 stages: the analogue of the cut uses levels 3 (see CHECK_CAT10.md)
        P=2**61-1
        while True:
            P-=2
            if P%4==3 and mp.libmp.isprime(P) and sqrt_mod(21,P): break
        K=Mod(P); A,b=cooper_verner(sqrt_mod(21,P),lambda n,d:K.conv(Q(n,d))); D=mk(K,A,b); R=D.reflected()
        r,x,g,_=support_low(D,3); r2,v,om_s,_=support_low(R,3); om=refl(K,om_s)
        print(f'Cooper-Verner: row of T_3 on stages 1..{12-r2}, column of E_3 on stages {r}..11, <om g> = 0: {K.iszero(intg(K,pmul(K,om,g)))}')
        for nm,A,b,s,k in (('Butcher(6,7)',*butcher67(),7,2),):
            K=Mod(2**61-1); D=mk(K,A,b); R=D.reflected(); r,x,g,_=support_low(D,k); r2,v,om_s,_=support_low(R,k); om=refl(K,om_s)
            print(f'{nm}: row of T_{k} on stages 1..{s+1-r2}, column of E_{k} on stages {r}..{s}, <om g> = 0: {K.iszero(intg(K,pmul(K,om,g)))}')
