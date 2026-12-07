"""Independent test of the statements of PROOF_H0.md on stored tableaux over finite fields, from the definitions.   Run: python3 tableaux.py   (about 20 s)
(i)  order 10, 14 stages (../order10_short/tableau_F*.txt): order conditions, minimality (words span), dimensions of F_k and Fh_k;
     Proposition 3 excludes dim F_6 = 6 when dim F_4 = 3, so dim F_6 >= 7 is predicted, and dim F_7 >= 8 by the by-product (its proof needs only p >= 10);
     E_5 = Ann(Fh_4), polynomial of e_14, the decomposition X = x_0 + nu e and the values V X = V A X = 0 with their polynomial expressions.
(ii) order 8, 10 stages, weight (1-t)^m/m! (../order8/datum_m*.txt): the complete argument of Sections 4 and 5: V evaluation at c, X evaluation at c', both nodes are
     zeros of the orthogonal cubic pi, Om = t pi/(t-c'), V A X = 0 and int_0^c Om = 0 in the field.  So the last step is tested on cases in which all hypotheses but the characteristic hold."""
import glob, os, re
here=os.path.dirname(os.path.abspath(__file__))
class T:
    def __init__(s,P,A,c,eta,b,m=0):
        s.P,s.A,s.c,s.eta,s.b,s.m,s.n=P,A,c,eta,b,m,len(c); n=s.n
        assert all(A[i][j]%P==0 for i in range(n) for j in range(i,n))
        assert all((sum(A[i][j]*eta[j] for j in range(n))-c[i]*eta[i])%P==0 for i in range(n))
def ech(rows,P):                       # reduced echelon basis with pivots
    B=[]
    for r in rows:
        r=[z%P for z in r]
        for p,b in B:
            if r[p]: f=r[p]; r=[(x-f*y)%P for x,y in zip(r,b)]
        p=next((i for i,z in enumerate(r) if z),None)
        if p is None: continue
        iv=pow(r[p],-1,P); r=[z*iv%P for z in r]; B=[(q,[(x-b[p]*y)%P for x,y in zip(b,r)]) for q,b in B]+[(p,r)]
    return sorted(B)
rank=lambda rows,P: len(ech(rows,P))
def kernel(rows,P,n):                  # all v with rows v = 0
    B=ech(rows,P); pv={p for p,_ in B}; out=[]
    for f in range(n):
        if f not in pv:
            v=[0]*n; v[f]=1
            for p,b in B: v[p]=-b[f]%P
            out.append(v)
    return out
def levels(A,D,z,K,P,shift):           # D_k: list of (column, coefficient of t^k) for all words of length k; letter A: t^j -> t^(j+1)/(j+1+shift)
    L=[[(z,1)]]
    for k in range(K):
        iv=pow(k+1+shift,-1,P) if (k+1+shift)%P else None; assert iv
        new={}
        for v,p in L[-1]:
            a=tuple(sum(x*y for x,y in zip(r,v))%P for r in A); new[(a,p*iv%P)]=1; new[(tuple(d*y%P for d,y in zip(D,v)),p)]=1
        L.append([(list(v),p) for v,p in new])
    return L
def spaces(L,D,z,P,K):                 # F[k]: basis;  graded, so F_k = sum over j<=k of {combinations of words of length j with zero polynomial}
    F=[[]]; pw=z; acc=[]
    for k in range(1,K+1):
        pw=[d*y%P for d,y in zip(D,pw)]; acc=[b for _,b in ech(acc+[[(x-p*y)%P for x,y in zip(v,pw)] for v,p in L[k]],P)]; F.append(acc)
    return F
def dot(u,v,P): return sum(x*y for x,y in zip(u,v))%P
def analyse(t,p,name):
    P,n,m=t.P,t.n,t.m; A,c,eta,b=t.A,t.c,t.eta,t.b
    fact=lambda k: 1 if k<=0 else k*fact(k-1)
    lm=lambda k: fact(k)*pow(fact(k+m+1),-1,P)%P                      # int t^k (1-t)^m / m!
    Kmax=min(p,P-1-m)
    L=levels(A,c,eta,min(p-1,9),P,0)
    assert all((dot(b,v,P)-q*lm(k))%P==0 for k in range(len(L)) for v,q in L[k]) and len(L)==p
    At=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; Dt=[(1-z)%P for z in c[::-1]]; zt=b[::-1]
    Lh=levels(At,Dt,zt,p-1,P,m)
    assert rank([v for k in L for v,_ in k],P)==n and rank([v for k in Lh for v,_ in k],P)==n        # minimal as a realization
    F=spaces(L,c,eta,P,p-1); G=spaces(Lh,Dt,zt,P,p-1); Fh=[[r[::-1] for r in g] for g in G]
    dF=[len(x) for x in F]; dFh=[len(x) for x in Fh]; print(f'{name}: p={p} n={n} dim F_0.. {dF}  dim Fh_0.. {dFh}')
    iv=pow(m+1,-1,P); h=[(dot(b,[A[i][j] for i in range(n)],P)-iv*b[j]*(1-c[j]))%P for j in range(n)]; assert not any(h)
    assert c[-1]==1; q=p//2
    if p>=10: assert all(d[6]>=7 and d[7]>=8 for d in (dF,dFh) if d[4]==3)
    powc=[[pow(ci,k,P)*e%P for ci,e in zip(c,eta)] for k in range(q+2)]
    # End polynomial: e_n in E_q = span(C^k eta, F_q) and E_q = Ann(Fh_{q-1})
    Eq=powc[:q+1]+F[q]; assert rank(Eq,P)==q+1+dF[q]==n-dFh[q-1] and all(dot(r,x,P)==0 for r in Fh[q-1] for x in Eq)
    e=[0]*(n-1)+[1]
    def express(x,k):                                                # polynomial of x in E_k (unique), asserts membership
        rows=powc[:k+1]+F[k]+[x]; K=kernel([list(z) for z in zip(*rows)],P,len(rows)); assert len(K)==1 and K[0][-1]
        f=-pow(K[0][-1],-1,P); return [z*f%P for z in K[0][:k+1]]
    Ge=express(e,q)
    # V: row on stages 2..q+2-(q==4) orthogonal to F_q ;  stage count dim F_q + 1
    s=dF[q]+1; K=kernel([f[1:1+s] for f in F[q]],P,s); assert len(K)==1 and K[0][-1]; V=[0]+K[0]+[0]*(n-1-s)
    s=dFh[q]+1; K=kernel([f[::-1][1:1+s] for f in Fh[q]],P,s); assert len(K)==1 and K[0][-1]; X=([0]+K[0]+[0]*(n-1-s))[::-1]
    assert all(dot(V,f,P)==0 for f in F[q]) and all(dot(f,X,P)==0 for f in Fh[q])
    mo=[dot(V,x,P) for x in powc[:q+1]]; ev=lambda f: sum(a*b for a,b in zip(f,mo))%P
    assert Ge[0]==0 and ev(Ge)==0                                     # V e = 0
    # X = x_0 + nu e, x_0 in E_{q-1}
    rows=powc[:q]+F[q-1]+[e,X]; K=kernel([list(z) for z in zip(*rows)],P,len(rows)); assert len(K)==1 and K[0][-1]
    f=-pow(K[0][-1],-1,P); Om=[z*f%P for z in K[0][:q]]; assert Om[0]==0 and any(Om)
    J=[0]+[o*pow(k+1,-1,P)%P for k,o in enumerate(Om)]
    AX=[dot(r,X,P) for r in A]; assert dot(V,X,P)==0==dot(V,AX,P) and ev(Om+[0])==0 and ev(J)==0
    print('   E_q = Ann Fh_(q-1); V e = V X = V A X = 0 agree with the polynomial values: True;  V on stages 2..%d, X on stages %d..%d'%(dF[q]+2,n-dFh[q]-1,n-1))
    if q==4:
        x=c[4]; assert c[3]==x and mo[1] and all(mo[k+1]==x*mo[k]%P for k in range(1,q))             # V is evaluation at c_4=c_5
        xs=c[n-5]; assert c[n-4]==xs!=1
        val=lambda f,y: sum(a*pow(y,k,P) for k,a in enumerate(f))%P
        rX=[sum(b[i]*(1-c[i])*pow(c[i],k,P)*X[i] for i in range(n))%P for k in range(q)]; assert rX[0] and all(rX[k]==rX[0]*pow(xs,k,P)%P for k in range(q))  # (8)
        pi=Ge[1:]; assert val(pi,x)==0==val(pi,xs) and x!=xs                                         # both nodes are zeros of the end polynomial /t
        prod=[(a-xs*b_)%P for a,b_ in zip([0]+Om[1:],Om[1:]+[0])]; i=next(i for i in range(4) if pi[i]); r=prod[i]*pow(pi[i],-1,P)%P
        assert r and all((r*a-b_)%P==0 for a,b_ in zip(pi,prod)) and val(J,x)==0                     # (9), (10)
        print(f'   c={x}, c\'={xs} (mod {P}): zeros of the end polynomial; Om = t pi/(t-c\'); int_0^c Om = 0 in this field: True')
for fn in sorted(glob.glob(here+'/../order10_short/tableau_F*.txt')):
    P=int(re.search(r'_F(\d+)_',fn).group(1)); d={}
    for l in open(fn):
        if l[0]!='#' and l.split(): w=l.split(); d[(w[0],)+tuple(map(int,w[1:-1]))]=int(w[-1])
    n=14; g=lambda *k: d.get(k,0)%P; r=range(1,n+1); t=T(P,[[g('a',i,j) for j in r] for i in r],[g('c',i) for i in r],[g('eta',i) for i in r],[g('b',i) for i in r])
    analyse(t,10,os.path.basename(fn))
for m,P in ((2,79),(3,1613),(4,23)):
    X=[l.split() for l in open(here+f'/../order8/datum_m{m}_F{P}.txt') if l[0]!='#' and l.split()]; g=lambda k:[[int(z)%P for z in l[1:]] for l in X if l[0]==k]
    analyse(T(P,g('A'),g('c')[0],g('eta')[0],g('b')[0],m),8,f'datum_m{m}_F{P}')
print('all assertions hold')
