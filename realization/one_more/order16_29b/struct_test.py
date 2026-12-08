"""struct_test.py FILE STAGES ORDER SIDE KMAX DIGITS TOL : spaces of one end of a stored method, from the definitions (mpmath, numerical).
SIDE = L: the method itself; R: the reflected method. Prints d_k, the pivots of F_k, the numbers dim T_k(s) (columns of E_k that vanish on 1..s),
the polynomials of T_5(11), T_7(15), the nodes and the block of A on the stages 12..15, and for even order with the minimal number of stages
the relations on the middle plane W = T_(q-1)(3q-9)."""
import sys
from mpmath import mp, mpf
fn,n,p,side,KM=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],int(sys.argv[5]); mp.dps=int(sys.argv[6]); TOL=mpf(sys.argv[7])
A=[[mpf(0)]*n for _ in range(n)]; b=[mpf(0)]*n
for l in open(fn):
    t=l.split()
    if not t or t[0][0]=='#': continue
    if t[0]=='a': A[int(t[1])-1][int(t[2])-1]=mpf(t[3])
    elif t[0]=='b': b[int(t[1])-1]=mpf(t[2])
c=[sum(r) for r in A]; eta=[mpf(1)]*n
if side=='R':
    A=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; c=[1-x for x in reversed(c)]; eta=list(reversed(b))
D=KM+3
def mA(v): return [sum(A[i][j]*v[j] for j in range(i) if v[j]!=0) for i in range(n)]+[mpf(0)]+[v[n+j]/(j+1) for j in range(D-1)]
def mC(v): return [c[i]*v[i] for i in range(n)]+[mpf(0)]+v[n:n+D-1]
def lin(v,f,w): return [x-f*y for x,y in zip(v,w)]
def nrm(v):
    m=max(abs(x) for x in v); return [x/m for x in v] if m else v
gap=[mpf(1),mpf(0)]
def ech(V,upto=None):
    """echelon form by first nonzero stage; returns [(stage, vector)], rest (vectors that vanish on all stages up to upto)"""
    V=[nrm(v) for v in V]; out=[]
    for i in range(n if upto is None else upto):
        if not V: break
        j=max(range(len(V)),key=lambda a:abs(V[a][i])); m=abs(V[j][i])
        if m<=TOL: gap[1]=max(gap[1],m); continue
        gap[0]=min(gap[0],m); w=V.pop(j); out.append((i+1,w)); V2=[]
        for v in V:
            u=lin(v,v[i]/w[i],w); u[i]=mpf(0); V2.append(u)
        V=[]
        for u in V2:
            m=max(abs(x) for x in u[:n])
            if m<=TOL: gap[1]=max(gap[1],m); continue
            V.append([x/m for x in u])
    return out,V
one=eta+[mpf(1)]+[mpf(0)]*(D-1); Cp=[one]
for k in range(KM): Cp.append(mC(Cp[-1]))
F={1:[]}
for k in range(2,KM+1):
    v=lin(mA(Cp[k-1]),mpf(1)/k,Cp[k]); G=F[k-1]+[mA(x) for x in F[k-1]]+[mC(x) for x in F[k-1]]+[v]
    F[k]=[w for _,w in ech(G)[0]]
print(fn.split('/')[-1],'side',side,' d_2.. =',[len(F[k]) for k in range(2,KM+1)])
for k in range(4,KM+1): print('  Piv F_%d ='%k,[i for i,_ in ech(F[k])[0]])
T={}
for k in range(4,KM+1):
    T[k]=ech(F[k]+Cp[:k+1])[0]; P=[i for i,_ in T[k]]; print('  Piv E_%d ='%k,P)
van=lambda k,s:[w for i,w in T[k] if i>s]
pol=lambda v:[mp.nstr(x,6) for x in v[n+1:n+KM+1]]
def rank(V):
    V=[nrm(v) for v in V]; r=0; m=len(V[0])
    while V:
        a,j=max(((a,j) for a in range(len(V)) for j in range(m)),key=lambda q:abs(V[q[0]][q[1]]))
        if abs(V[a][j])<=TOL: gap[1]=max(gap[1],abs(V[a][j])); break
        gap[0]=min(gap[0],abs(V[a][j])); w=V.pop(a); V=[lin(v,v[j]/w[j],w) for v in V]; r+=1
    return r
def Q2(v): x=v; return [x,mC(x),mC(mC(x)),mA(x),mC(mA(x)),mA(mA(x))]
if KM>=7:
    print('  nodes 8..19:',[mp.nstr(c[i],8) for i in range(7,min(19,n))])
    for v in van(5,11): print('  T_5(11): polynomial',pol(v),'first stage',min(i+1 for i in range(n) if abs(v[i])>TOL),' dim Q_2 =',rank([x[n:] for x in Q2(v)]))
    print('  A on 12..15 (a_ij, i>j):',{(i,j):mp.nstr(A[i-1][j-1],5) for i in range(13,16) for j in range(12,i)})
    print('  dim T_6(11..14) =',[len(van(6,s)) for s in range(11,15)],' dim T_7(11..17) =',[len(van(7,s)) for s in range(11,18)])
    if van(5,11) and KM>=8:
        v=van(5,11)[0]; g=lambda x:lin(mC(mC(x)),1,lin([ (c[11]+c[12])*y for y in mC(x)],c[11]*c[12],x)); W=van(7,15)
        if abs(c[11]-c[12])>TOL: print('  rank of T_7(15) alone, with g(C)v, A^2 v:',rank([x[n:] for x in W]),rank([x[n:] for x in W+[g(v),mA(mA(v))]]))
q=p//2
if p%2==0 and n==5*q-11 and KM>=q:
    s0=3*q-9; W=van(q-1,s0); S=van(q,s0); e=[mpf(0)]*(n+D); e[n-1]=mpf(1)
    print('  middle: dim T_%d(%d) ='%(q-1,s0),len(W),', dim T_%d(%d) ='%(q,s0),len(S))
    L=[e]+[x for w in W for x in (w,mC(w),mA(w))]; print('  rank of e_n, W, CW, AW (7 columns) =',rank([x[:n] for x in L]))
    Z=lambda x:lin(lin(mA(mA(x)),1,mC(mA(x))),-1,mA(mC(x)))
    print('  largest entry of ZW (stages):',[mp.nstr(max(abs(y) for y in Z(nrm(w))[:n]),3) for w in W])
print('  smallest accepted / largest rejected:',mp.nstr(gap[0],3),mp.nstr(gap[1],3))
