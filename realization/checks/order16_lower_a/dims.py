# dims.py FILE STAGES ORDER KMAX DIGITS TOLEXP: dimensions and pivots of E_k, F_k at both ends of a stored method (numerical, own code).
# Columns carry their polynomial. A stage is a pivot if the largest remaining entry there exceeds 10^-TOLEXP times the column size.
import sys
from mpmath import mp, mpf
fn,n,p,kmax,dig,tole=sys.argv[1],*map(int,sys.argv[2:7]); mp.dps=dig; tol=mpf(10)**(-tole)
A=[[mpf(0)]*n for _ in range(n)]; b=[mpf(0)]*n
for l in open(fn):
    w=l.split()
    if not w or w[0][0]=='#': continue
    if w[0]=='a': A[int(w[1])-1][int(w[2])-1]=mpf(w[3])
    elif w[0]=='b': b[int(w[1])-1]=mpf(w[2])
NP=kmax+4
class M:                       # a tableau; columns are lists of length n (entries) + NP (polynomial coefficients)
    def __init__(s,A,c,eta): s.A=[[(j,x) for j,x in enumerate(r) if x!=0] for r in A]; s.c=c; s.eta=eta
    def a(s,v): return [sum((x*v[j] for j,x in r),mpf(0)) for r in s.A]+[mpf(0)]+[v[n+j]/(j+1) for j in range(NP-1)]
    def C(s,v): return [x*y for x,y in zip(s.c,v)]+[mpf(0)]+v[n:n+NP-1]
    def Z(s,v): return add(add(s.a(s.a(v)),s.C(s.a(v)),-1),s.a(s.C(v)))
def add(u,v,f=1): return [x+f*y for x,y in zip(u,v)]
gap=[mpf(10)**9,mpf(0)]        # smallest accepted, largest rejected pivot (relative)
def size(v): return max(abs(x) for x in v[:n])
def ech(V):                    # echelon form by first nonzero stage: list of (stage, column)
    V=[[x/size(v) for x in v] for v in V if size(v)>tol]; B=[]
    for i in range(n):
        if not V: break
        m=max(range(len(V)),key=lambda t:abs(V[t][i])); x=abs(V[m][i])
        if x<=tol:
            gap[1]=max(gap[1],x); continue
        gap[0]=min(gap[0],x); pv=V.pop(m); pv=[y/pv[i] for y in pv]; B.append((i+1,pv)); V2=[]
        for v in V:
            v=add(v,pv,-v[i]); v[i]=mpf(0); s=size(v)
            if s>tol: V2.append(v)
            else: gap[1]=max(gap[1],s)
        V=V2
    return B
def spaces(T):
    one=T.eta+[mpf(1)]+[mpf(0)]*(NP-1); pw=[one]
    for k in range(kmax+1): pw.append(T.C(pw[-1]))
    F={1:[]}; E={}
    for k in range(2,kmax+1):
        prev=[v for _,v in F[k-1]]
        F[k]=ech(prev+[T.a(v) for v in prev]+[T.C(v) for v in prev]+[add([k*x for x in T.a(pw[k-1])],pw[k],-1)])
    for k in range(2,kmax+1): E[k]=ech([v for _,v in F[k]]+pw[:k+1])
    return F,E
c=[sum(r,mpf(0)) for r in A]
h=max(abs(sum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n))
L=M(A,c,[mpf(1)]*n); R=M([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[1-c[n-1-i] for i in range(n)],b[::-1])
print(fn.split('/')[-1],'n',n,'p',p,' |bA-b(1-C)| =',mp.nstr(h,3))
S={'L':(L,)+spaces(L),'R':(R,)+spaces(R)}
def rank(V): return len(ech(V))
def T_(E,k,s): return [v for q,v in E[k] if q>s]
for side in 'LR':
    T,F,E=S[side]; oT,oF,oE=S['R' if side=='L' else 'L']
    print(' side',side,' d_2.. =',[len(F[k]) for k in range(2,kmax+1)])
    for k in range(4,kmax+1): print('   Piv F_%d'%k,[q for q,_ in F[k]],' Piv E_%d'%k,[q for q,_ in E[k]])
    q=p//2
    if p%2==0 and kmax>=q and n==5*q-11:   # equality in the count: the formulas of 2.2 with the numbers adapted
        ok=all(len(T_(E,q,s))==n-s-len(oF[q-1])+sum(x>n-s for x,_ in oF[q-1]) for s in range(1,n))
        ok2=all(len(T_(E,q-1,s))==n-s-(n-len(E[q-1]))+sum(x>n-s for x,_ in oF[q]) for s in range(1,n))
        s0=3*q-9; W=T_(E,q-1,s0); ZW=[T.Z(v) for v in W]; d=n-(s0+1)-len(oE[q-2])+len(T_(oE,q-2,n-s0-1))
        print('   2.2: dim T_%d(s) ok for all s:'%q,ok,'; dim T_%d(s) ok for all s:'%(q-1),ok2)
        print('   dim T_%d(%d) ='%(q-1,s0),len(W),'; rank of ZW =',len(ech([v for v in ZW if size(v)>tol])),', size',[mp.nstr(size(v),3) for v in ZW],'; dimension of the space that contains ZW (at order 16 it is 0):',d)
        en=[mpf(0)]*(n-1)+[mpf(1)]+[mpf(0)]*NP; print('   rank of e_n, W, CW, AW (7 columns):',rank([en]+W+[T.C(v) for v in W]+[T.a(v) for v in W]))
    if kmax>=8 and [len(F[k]) for k in (5,6,7)]==[5,7,9]:
        print('   dim T_6(11..14) =',[len(T_(E,6,s)) for s in range(11,15)],' dim T_5(10..12) =',[len(T_(E,5,s)) for s in range(10,13)],' dim T_7(11..18) =',[len(T_(E,7,s)) for s in range(11,19)])
        V=T_(E,5,11)
        for v in V[:1]:
            s=size(v); z=[mp.nstr(size(T.Z(x))/s,3) for x in (v,T.a(v),T.C(v))]
            pol=lambda x:[mpf(0)]*(n-NP)+x[n:]+[mpf(0)]*NP
            Q2=[v,T.C(v),T.C(T.C(v)),T.a(v),T.C(T.a(v)),T.a(T.a(v))]
            print('   v in T_5(11): |Zv|,|ZAv|,|ZCv| =',z,' dim Q_2(v0) =',rank([pol(x) for x in Q2]))
            o=T.a(v);u=T.a(o); f=lambda x:mp.nstr(x,5)
            print('   nodes 12..18',[f(T.c[i]) for i in range(11,18)]); print('   v',[f(x) for x in v[11:18]]); print('   Av',[f(x) for x in o[11:18]]); print('   A^2v',[f(x) for x in u[11:18]])
            print('   nonzero a_ij, 12<=j<i<=15:',[(i+1,j+1) for i in range(11,15) for j,x in T.A[i] if j>=11 and abs(x)>tol])
        en=[mpf(0)]*(n-1)+[mpf(1)]+[mpf(0)]*NP; B8=[v for _,v in E[8]]; print('   e_n in E_8:',rank(B8+[en])==len(B8))
print(' smallest accepted / largest rejected pivot:',mp.nstr(gap[0],3),mp.nstr(gap[1],3))
