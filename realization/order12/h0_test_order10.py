"""Test of Sections 2 and 4 of PROOF_H0.md on the analogous case: order 10, 14 stages, over F_P (stored tableaux of realization/checks/order10_short). Exact modulo P.
V = row on stages 2..7 orthogonal to F_5; X = column on stages 8..13 orthogonal to Fh_5 (the reflection of V). Computed from the definitions, and then checked:
(a) V e_14 = 0 and V(t L_5')(C)eta = 0;  (b) X = x0 + nu e_14 with x0 in E_4 with polynomial Om, Om(0) = 0, and psi(C) paired with X equals <psi Om> for psi in (1-t)P_4;
(c) V Om(C)eta = 0 and V (J Om)(C) eta = 0.   Command: python3 h0_test_order10.py"""
import glob, os, sympy as sp
here=os.path.dirname(os.path.abspath(__file__))
def rref(M,P):
    M=[[z%P for z in r] for r in M]; piv=[]; r=0
    for c in range(len(M[0])):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; iv=pow(M[r][c],-1,P); M[r]=[z*iv%P for z in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(z-f*w)%P for z,w in zip(M[i],M[r])]
        piv.append(c); r+=1
    return M[:r],piv
def null(M,P):
    n=len(M[0]); R,pv=rref(M,P); out=[]
    for f in [c for c in range(n) if c not in pv]:
        v=[0]*n; v[f]=1
        for r,p in zip(R,pv): v[p]=-r[f]%P
        out.append(v)
    return out
def load(fn):
    P=int(os.path.basename(fn).split('_F')[1].split('_')[0]); d={}
    for l in open(fn):
        w=l.split()
        if w and w[0][0]!='#': d[(w[0],)+tuple(map(int,w[1:-1]))]=int(w[-1])
    s=max(k[1] for k in d); g=lambda *k:d.get(k,0)%P; r=range(1,s+1)
    return P,s,[[g('a',i,j) for j in r] for i in r],[g('c',i) for i in r],[g('eta',i) for i in r],[g('b',i) for i in r]
def S_(A,D,z,K,P):
    """basis of S_K, rows = (polynomial coefficients 0..K, column)"""
    S=[[1]+[0]*K+z]
    for k in range(K):
        S=rref(S+[[0]+[r[i]*pow(i+1,-1,P)%P for i in range(K)]+[sum(a*b for a,b in zip(R,r[K+1:]))%P for R in A] for r in S]
                +[[0]+r[:K]+[d*y%P for d,y in zip(D,r[K+1:])] for r in S],P)[0]
    return S
t=sp.symbols('t'); G=[int(z) for z in sp.Poly(sp.expand(t*sp.diff(sp.legendre(5,2*t-1),t)),t).all_coeffs()[::-1]]
n_ok=0
for fn in sorted(glob.glob(here+'/../checks/order10_short/tableau_F*.txt')):
    P,s,A,c,eta,b=load(fn)
    if P<30: continue
    assert s==14
    F5=[r[6:] for r in S_(A,c,eta,5,P) if not any(r[:6])]; assert len(F5)==5
    V,=null([f[1:7] for f in F5],P); V=[0]+V+[0]*7                       # unique row on stages 2..7
    mom=[sum(v*pow(ci,k,P)*e for v,ci,e in zip(V,c,eta))%P for k in range(6)]    # V C^k eta
    ev=lambda f: sum(a*m for a,m in zip(f,mom))%P
    assert ev(G)==0                                                        # (a)
    At=[[A[s-1-j][s-1-i] for j in range(s)] for i in range(s)]
    Fh5=[r[6:][::-1] for r in S_(At,[(1-z)%P for z in c[::-1]],b[::-1],5,P) if not any(r[:6])]; assert len(Fh5)==5
    X,=null([f[7:13] for f in Fh5],P); X=[0]*7+X+[0]
    S4=S_(A,c,eta,4,P); rows=[r+[0] for r in S4]+[[0]*5+[0]*13+[1]+[1],[0]*5+X+[0]]  # combination S4 + nu e_14 = X
    rel=[v for v in null([list(z) for z in zip(*[r[5:19] for r in rows])],P)]
    assert len(rel)==1 and rel[0][-1]; v=[-z*pow(rel[0][-1],-1,P)%P for z in rel[0][:-1]]
    Om=[sum(a*r[i] for a,r in zip(v,S4))%P for i in range(5)]; assert Om[0]==0 and any(Om)
    for k in range(5):                                                     # (b) psi = (1-t) t^k
        lhs=sum(bi*(1-ci)*pow(ci,k,P)*x for bi,ci,x in zip(b,c,X))%P
        rhs=sum(o*(pow(i+k+1,-1,P)-pow(i+k+2,-1,P)) for i,o in enumerate(Om))%P
        assert lhs==rhs
    assert ev(Om+[0])==0 and ev([0]+[o*pow(i+1,-1,P)%P for i,o in enumerate(Om)])==0      # (c)
    n_ok+=1; print(os.path.basename(fn),'(a), (b), (c) hold')
assert n_ok>=3
