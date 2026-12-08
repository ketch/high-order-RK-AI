"""Proof with interval (ball) arithmetic that a real DIRK tableau with 20 stages and c = A1 satisfies all caterpillar conditions of order 14. See CHECK.md, Section 1.
Basis e_j = t^j/j!: J e_j = e_{j+1}, t e_j = (j+1) e_{j+1}, int v(1-t)u(t): e_i, e_k -> 1/(i+k+1)!. Nothing is imported except ball.py; start.json only gives the center.
usage: certify.py [MODE]; modes that must fail: shift, pairing, dropped, node, order15, perturb"""
import sys, json, itertools
from fractions import Fraction as Fr
from math import factorial as fac
import numpy as np, scipy.linalg as sl
from ball import B, dot, solve, P
import ball
MODE=sys.argv[1] if len(sys.argv)>1 else ''; assert MODE in ('','shift','pairing','dropped','node','order15','perturb')
st=json.load(open('start.json')); RHO=Fr(1,10**70)
ORD={6:5,7:6,8:6,9:7,10:7}; PRE={6:('a','w'),7:('a','b'),8:('a','b','c'),9:('c','d'),10:('c','d','e')}; NM={6:'b',7:'c',8:'d',9:'e',10:'f'}
# ---------- unknowns: (half, name, index); the entries k7 = k9 = 0 are constants
V=[]; X0=[]
for h in range(2):
    for nm in ['th','xi','a','b','k6','x6','g6','m6','c','x7','g7','m7','d','k8','x8','g8','m8','e','x9','g9','m9','f','k10','x10','g10','m10','u','v']:
        for i,x in enumerate(st[h][nm]): V.append((h,nm,i)); X0.append(Fr(x))
IX={v:i for i,v in enumerate(V)}; nv=len(V)
# a polynomial of degree <= 2 is a list of (coefficient, i, j) with i, j indices of unknowns; j = -1: linear term
EQ=[]; NAME=[]
def add(name,terms): EQ.append([(Fr(q),i,j) for q,i,j in terms]); NAME.append(name)
def mom(h,nm,j): return IX[h,'a',j] if nm=='w' else IX[h,nm,j-1]          # moment j = 1,2,... ; w_j = a_{j+1}
DROP={7:3,9:3}              # the equation (T_j) that is left out for stages 7 and 9 and proved afterwards
for h in range(2):
    for j in range(1,5): add((h,'a',j),[(j+1,IX[h,'a',j],-1),(-1,IX[h,'xi',0],IX[h,'a',j-1]),(-1,IX[h,'th',0],IX[h,'a',j])])
    for s in range(6,11):
        y=NM[s]
        for j in range(1,ORD[s]):
            t=[(1,mom(h,y,j+1),-1)]+[(-1,IX[h,'g%d'%s,q],mom(h,z,j)) for q,z in enumerate(PRE[s])]
            if s not in (7,9): t.append((-1,IX[h,'k%d'%s,0],mom(h,y,j)))
            add((h,'J',s,j),t)
            if DROP.get(s)==j: continue
            add((h,'T',s,j),[(j+1,mom(h,y,j+1),-1),(-1,IX[h,'x%d'%s,0],mom(h,y,j))]+[(-1,IX[h,'m%d'%s,q],mom(h,z,j)) for q,z in enumerate(PRE[s])])
    for s in range(7,11):
        for u in 'uv': add((h,'ker',s,u),[(1,mom(h,NM[s],j),IX[h,u,j-1]) for j in range(1,7)])
def pairing(kind,v,u):      # B(v,u), B(v,Ju), B(v,tu); v of the second half, u of the first
    return [({'X':Fr(1,fac(i+k+1)),'Y':Fr(1,fac(i+k+2)),'Z':Fr(k+1,fac(i+k+2))}[kind],IX[1,v,i-1],IX[0,u,k-1]) for i in range(1,7) for k in range(1,7)]
PAIRS=[(k,v,u) for k in 'XYZ' for v in 'uv' for u in 'uv']
def evalF(x,eqs): return [sum((x[i]*x[j]*q if j>=0 else x[i]*q for q,i,j in e),B(0)) for e in eqs]
def jac(x,eqs):             # sparse rows {variable: value}
    out=[]
    for e in eqs:
        r={}
        for q,i,j in e:
            if j<0: r[i]=r.get(i,B(0))+q
            else: r[i]=r.get(i,B(0))+x[j]*q; r[j]=r.get(j,B(0))+x[i]*q
        out.append(r)
    return out
fl=lambda b: b.m/ball.ONE
def dense(x,eqs):
    M=np.zeros((len(eqs),nv))
    for a,r in enumerate(jac(x,eqs)):
        for i,y in r.items(): M[a,i]=fl(y)
    return M
x0=[B.of(q) for q in X0]; base=len(EQ)
# ---------- 8 of the 12 pairings, then the square subsystem (pivoted QR in double precision; only a choice)
allE=EQ+[pairing(*p) for p in PAIRS]; scale=np.array([max(abs(fl(y)),1e-3) for y in x0]); M=dense(x0,allE)*scale; M/=np.linalg.norm(M,axis=1)[:,None]
print('unknowns',nv,' equations without pairings',base,' smallest singular value %.2e'%np.linalg.svd(M[:base])[1][-1])
s=np.linalg.svd(M)[1]; print('with all 12 pairings: singular values',['%.1e'%y for y in s[-6:]],'(rank %d = %d + 8 expected)'%((s>1e-12).sum(),base))
N0=sl.null_space(M[:base]); pk=sorted(int(i) for i in sl.qr((M[base:]@N0).T,pivoting=True)[2][:8]); USE=[PAIRS[i] for i in pk]; REST=[p for p in PAIRS if p not in USE]
SYS=EQ+[pairing(*p) for p in USE]; n=len(SYS); M=dense(x0,SYS)*scale; M/=np.linalg.norm(M,axis=1)[:,None]
VAR=sorted(int(i) for i in sl.qr(M,pivoting=True)[2][:n]); FIX=[i for i in range(nv) if i not in VAR]; POS={i:k for k,i in enumerate(VAR)}
print('square system: %d equations; smallest singular value %.2e; fixed unknowns:'%(n,np.linalg.svd(M[:,VAR])[1][-1]),[V[i] for i in FIX])
# ---------- Newton with the exact residual and a fixed approximate inverse, then an accurate approximate inverse
def midmat(x):
    A=[[B(0)]*n for _ in range(n)]
    for a,r in enumerate(jac(x,SYS)):
        for i,y in r.items():
            if i in POS: A[a][POS[i]]=B(y.m)
    return A
def inverse(A):             # approximate inverse (midpoints), 1000 bits
    n=len(A); W=[[y.m for y in A[i]]+[ball.ONE*(i==j) for j in range(n)] for i in range(n)]
    for c in range(n):
        k=max(range(c,n),key=lambda i:abs(W[i][c])); W[c],W[k]=W[k],W[c]; p=W[c][c]; W[c]=[(y<<P)//p if y else 0 for y in W[c]]
        for i in range(n):
            g=W[i][c]
            if i!=c and g: W[i]=[a-((g*b)>>P) if b else a for a,b in zip(W[i],W[c])]
    return [w[n:] for w in W]
x=[B(y.m) for y in x0]
for it in range(3):
    if it in (0,1): Y=inverse(midmat(x))
    f=evalF(x,SYS); d=[sum(p*q.m for p,q in zip(r,f))>>P for r in Y]; print(' Newton step %.2e'%(max(map(abs,d))/ball.ONE) )
    for k,i in enumerate(VAR): x[i]=B(x[i].m-d[k])
f=evalF(x,SYS); d=[sum(p*q.m for p,q in zip(r,f))>>P for r in Y]
for k,i in enumerate(VAR): x[i]=B(x[i].m-d[k])
if MODE=='shift': x[VAR[0]]=B(x[VAR[0]].m+(ball.ONE//10**60))
if MODE=='pairing': q,i,j=SYS[-1][0]; SYS[-1][0]=(q+Fr(1,10**60),i,j)
# ---------- Krawczyk: K(box) = c - Y F(c) + (1 - Y F'(box))(box - c), inside the open box => a zero in the box, unique there
rad=B.of(0,RHO); box=[B(y.m,rad.r) if i in POS else y for i,y in enumerate(x)]; f=evalF(x,SYS); JB=jac(box,SYS); worst=0; contr=0
for k in range(n):
    r=[B(y) for y in Y[k]]; s=B(0)
    for a in range(n): s=s-r[a]*f[a]
    row=[B(0)]*n
    for a in range(n):
        if r[a].m:
            for i,y in JB[a].items():
                if i in POS: row[POS[i]]=row[POS[i]]+r[a]*y
    row[k]=row[k]-1; c=sum(abs(y.m)+y.r for y in row); contr=max(contr,c); worst=max(worst,abs(s.m)+s.r+((c*rad.r)>>P)+1)
print('box radius %.1e, image radius %.2e, contraction %.2e'%(float(RHO),worst/ball.ONE,contr/ball.ONE))
if not(worst<rad.r and contr<ball.ONE): print('TEST FAILS: no statement'); sys.exit(1)
print('[I] unique zero in the box'); x=[B(y.m,worst) if i in POS else y for i,y in enumerate(x)]
G=lambda h,nm,i=0: x[IX[h,nm,i]]; vec=lambda h,nm: [x[IX[h,nm,i]] for i in range(len(st[h][nm]))]
NZ={}
def nonzero(y,what):
    if y.has0(): print('CANNOT EXCLUDE 0:',what); sys.exit(1)
    NZ[what]=min(NZ.get(what,(Fr(10**9),))[0],y.mig()),
def det(M):                 # fraction-free enough for the small sizes used here
    n=len(M); W=[r[:] for r in M]; D=B.of(1)
    for c in range(n):
        k=max(range(c,n),key=lambda i:abs(W[i][c].m)); 
        if k!=c: W[c],W[k]=W[k],W[c]; D=-D
        if W[c][c].has0(): return B(0,ball.ONE)
        D=D*W[c][c]; f=W[c][c].inv()
        for i in range(c+1,n): g=W[i][c]*f; W[i]=[a-g*b for a,b in zip(W[i],W[c])]
    return D
def minor(rows,k,what,cols=None):     # some k x k minor is nonzero (columns chosen in double precision)
    A=np.array([[fl(y) for y in r] for r in rows]); cols=list(range(A.shape[1])) if cols is None else cols
    best=max(itertools.product(itertools.combinations(range(len(rows)),k),itertools.combinations(cols,k)),key=lambda q:abs(np.linalg.det(A[np.ix_(*q)]))); nonzero(det([[rows[a][b] for b in best[1]] for a in best[0]]),what); return best
halves=[]; S=lambda u:[B(0)]+list(u); Tt=lambda u:[B(0)]+[y*(j+1) for j,y in enumerate(u,1)]; rel=[]
for h in range(2):
    a,b,c,d,e,f=[vec(h,q) for q in 'abcdef']; w=a[1:]; mo={'a':a,'b':b,'c':c,'d':d,'e':e,'f':f,'w':w}
    # (i) the equations left out: D lies in the span of the given functionals on e_1..e_m and vanishes at all indices but one
    for s,span,m in ((7,(a,b,w),4),(9,(a,b,c,d),5)):
        idx=[i-1 for i in range(1,m+1) if i+1!=DROP[s]]; nonzero(det([[r[i] for i in idx] for r in span]),'minor for the equation left out, stage %d'%s)
        j=DROP[s]; y=mo[NM[s]]; res=(j+1)*y[j]-G(h,'x%d'%s)*y[j-1]-sum((G(h,'m%d'%s,q)*mo[z][j-1] for q,z in enumerate(PRE[s])),B(0))
        assert res.has0(); print(' half %d, stage %d: equation left out, enclosure %.1e +- %.1e'%(h+1,s,fl(res),res.r/ball.ONE))
    # (ii) kernels
    minor([r[:5] for r in (a,b,c,d,e,f)],5,'Ker_5 = 0'); minor([r[:6] for r in (c,d,e,f)],4,'dim Ker_6 = 2'); minor([vec(h,'u'),vec(h,'v')],2,'u, v independent'); minor([e,f],2,'dim Ker_7 = 5')
    U=[vec(h,'u'),vec(h,'v')]; six=[q+[B(0)] for q in U]+[S(q) for q in U]+[Tt(q) for q in U]
    # (iii) relation between the six vectors of U, JU, tU in the 5-dimensional Ker_7
    rows,cols=minor(six,5,'dim(U+JU+tU) = 5'); o=[i for i in range(6) if i not in rows][0]; q=solve([[six[i][k] for i in rows] for k in cols],[[-six[o][k]] for k in cols]); r=[None]*6; r[o]=B.of(1)
    for i,y in zip(rows,q): r[i]=y[0]
    rel.append(r)
    # (iv) stages 2, 3, 4 and the matrices in the basis r_1 (origin), ..., r_10; functionals with nu(1) = 0
    k3,k4=[B.of(Fr(st[h][q][0])) for q in ('k3','k4')]; th,xi=G(h,'th'),G(h,'xi'); v=[w[j+1]-k4*w[j] for j in range(3)]; q=[v[j+1]-k3*v[j] for j in range(2)]
    nonzero(q[0],'first moment of r_2'); k2=q[1]/q[0]; Dt=v[0]*q[1]-v[1]*q[0]; nonzero(Dt,'determinant for stage 3'); x3=(2*v[1]*q[1]-3*v[2]*q[0])/Dt; m3=(3*v[2]*v[0]-2*v[1]*v[1])/Dt
    Z=B(0); AA=[[Z]*10 for _ in range(10)]; CC=[[Z]*10 for _ in range(10)]; pos={'w':3,'a':4,'b':5,'c':6,'d':7,'e':8,'f':9}
    AA[1][1]=k2; CC[1][1]=2*k2; AA[2][2]=k3; AA[2][1]=B.of(1); CC[2][2]=x3; CC[2][1]=m3; AA[3][3]=k4; AA[3][2]=B.of(1); CC[3][3]=xi+(th-1)*k4; CC[3][2]=th-1; AA[4][3]=B.of(1); CC[4][4]=xi; CC[4][3]=th
    for s in range(6,11):
        if s not in (7,9): AA[s-1][s-1]=G(h,'k%d'%s)
        CC[s-1][s-1]=G(h,'x%d'%s)
        for i,z in enumerate(PRE[s]): AA[s-1][pos[z]]=G(h,'g%d'%s,i); CC[s-1][pos[z]]=G(h,'m%d'%s,i)
    nu=[None,q,v,w,a,b,c,d,e,f]
    for s in range(1,10): AA[s][0]=CC[s][0]=nu[s][0]
    # (v) functional property on all e_j, 1 <= j < order (consistency of the matrices with the equations)
    for s in range(1,10):
        for j in range(1,len(nu[s])):
            for L,val in ((AA,nu[s][j]),(CC,(j+1)*nu[s][j])):
                y=val
                for i in range(1,s+1):
                    g=L[s][i]
                    if g.m or g.r: y=y-g*nu[i][j-1]        # IndexError if a row of too low order were used
                assert y.has0() and y.r<ball.ONE//10**60,(h,s,j)
    # (vi) C diagonal: T CC = diag T, T unit lower triangular; eta = T e_1; then eta = 1
    xs=[CC[i][i] for i in range(10)]
    if MODE=='node' and h==1: xs[6]=1-halves[0][1][6]
    for i in range(10):
        for j in range(i): nonzero(xs[i]-xs[j],'difference of two nodes of a half')
    T=[[Z]*10 for _ in range(10)]
    for i in range(10):
        T[i][i]=B.of(1)
        for j in range(i-1,-1,-1): T[i][j]=sum((T[i][k]*CC[k][j] for k in range(j+1,i+1)),B(0))/(xs[i]-xs[j])
        nonzero(T[i][0],'eta of a stage in its own half')
    T=[[y/r[0] if j<=i else Z for j,y in enumerate(r)] for i,r in enumerate(T)]; TA=[[dot(T[i],[AA[k][j] for k in range(10)]) for j in range(10)] for i in range(10)]
    A_=[[Z]*10 for _ in range(10)]        # A_ T = T AA, backward substitution
    for i in range(10):
        for j in range(i,-1,-1): A_[i][j]=(TA[i][j]-sum((A_[i][k]*T[k][j] for k in range(j+1,i+1)),B(0)))/T[j][j]
    halves.append((A_,xs))
# ---------- the other four pairings
R=[]; ix={p:i for i,p in enumerate(PAIRS)}; ru,rv=rel
for v in 'uv':
    r=[B(0)]*12
    for j,u in enumerate('uv'): r[ix['X',v,u]]=ru[j]; r[ix['Y',v,u]]=ru[2+j]; r[ix['Z',v,u]]=ru[4+j]
    R.append(r)
for u in 'uv':              # B(Jv,u) = B(v,Ju), B(tv,u) = B(v,u) - B(v,tu)
    r=[B(0)]*12
    for j,v in enumerate('uv'): r[ix['X',v,u]]=rv[j]+rv[4+j]; r[ix['Y',v,u]]=rv[2+j]; r[ix['Z',v,u]]=-rv[4+j]
    R.append(r)
PV=[evalF(x,[pairing(*p)])[0] for p in PAIRS]
for r in R: assert dot(r,PV).has0()
if MODE=='dropped':         # control: four pairings whose vanishing does not follow (all X) must give an undecided determinant or be rejected
    REST=[PAIRS[i] for i in (0,1,2,3)]; D=det([[r[ix[p]] for p in REST] for r in R]); print('determinant for another choice of four pairings: %.2e +- %.1e'%(fl(D),D.r/ball.ONE))
nonzero(det([[r[ix[p]] for p in REST] for r in R]),'determinant for the other four pairings'); print('pairings used:',USE,' following from the relations:',REST); assert all(y.has0() for y in PV)
# ---------- joining: no common node; the tableau from the uniqueness argument
(A1,x1),(Ar,xr)=halves
for y in x1:
    for z in xr: nonzero(y+z-1,'difference of nodes of the two halves')
def closure(A,c,need,L):    # words of length <= L whose columns on the half are independent: (polynomial = q e_d, column)
    out=[]; G=np.zeros((0,10)); layer=[(Fr(1),0,[B.of(1)]*10)]
    for l in range(L+1):
        for e in layer:
            if len(out)<need:
                v=np.array([fl(y) for y in e[2]]); v/=np.linalg.norm(v); H=np.vstack([G,v])
                if np.linalg.svd(H)[1][-1]>1e-8: G=H; out.append(e)
        layer=[z for q,d,y in layer for z in ((q,d+1,[dot(r,y) for r in A]),(q*(d+1),d+1,[p*t for p,t in zip(c,y)]))][:80]
    assert len(out)==need; return out
W1=closure(A1,x1,10,6); Wr=closure(Ar,xr,10,6); I=[[B.of(int(i==j)) for j in range(10)] for i in range(10)]
co=solve([[Wr[k][2][i] for k in range(10)] for i in range(10)],I)         # sum_k co[k][i] psi_k = e_i on the reflected half
pair=lambda u,q,d,kind: sum((y*(q*{'1':Fr(1,fac(i+d+1)),'J':Fr(1,fac(i+d+2)),'t':Fr(d+1,fac(i+d+2))}[kind]) for i,y in u.items()),B(0))
PhiT=[[e[2][s] for s in range(10)] for e in W1]; rho=[]; eta2=[]; us=[]
for i in range(10):         # i = position in the reflected half; b u_i = (rho_i, e_i)
    u={}
    for k,(q,d,_) in enumerate(Wr): u[d]=u.get(d,B(0))+co[k][i]*q
    y=1-xr[i]; sol=solve([[r[s]*(x1[s]-y) for s in range(10)] for r in PhiT],[[pair(u,q,d,'t')-y*pair(u,q,d,'1')] for q,d,_ in W1]); r=[z[0] for z in sol]
    rho.append(r); us.append(u); eta2.append(pair(u,Fr(1),0,'1')-sum(r,B(0))); nonzero(eta2[-1],'eta of a stage of the second half (= weight)')
A2=[[Ar[9-j][9-i] for j in range(10)] for i in range(10)]; c2=[1-y for y in reversed(xr)]; rho=rho[::-1]; us=us[::-1]; eta2=eta2[::-1]
low=lambda kind,app:[[pair(us[i],q,d,kind)-dot(rho[i],app(y)) for q,d,y in W1] for i in range(10)]      # second block of v eta (or A v eta) for the words W1
V2=low('1',lambda y:y); AV2=low('J',lambda y:[dot(r,y) for r in A1]); RH=[[AV2[i][k]-dot(A2[i],[V2[l][k] for l in range(10)]) for i in range(10)]+[None] for k in range(10)]
for k,(q,d,_) in enumerate(W1): RH[k][10]=B.of(q*Fr(1,fac(d+1)))-sum((V2[l][k] for l in range(10)),B(0))
so=solve(PhiT,RH); Bl=[[so[s][i] for s in range(10)] for i in range(10)]; b1=[so[s][10] for s in range(10)]
eta=[B.of(1)]*10+eta2; c=x1+c2; Z=B(0); A=[A1[i]+[Z]*10 for i in range(10)]+[Bl[i]+A2[i] for i in range(10)]; b=b1+[B.of(1)]*10
A=[[A[i][j]*eta[j]/eta[i] if j<=i else Z for j in range(20)] for i in range(20)]; b=[p*q for p,q in zip(b,eta)]
print('certified nonzero, smallest absolute values:'); [print('   %-62s %.3e'%(k,float(v[0]))) for k,v in NZ.items()]
print('tableau: widest enclosure of an entry %.1e; zero diagonal entries'%(max(y.r for r in A+[b] for y in r)/ball.ONE),[i+1 for i in range(20) if A[i][i].has0()],'(exactly 0: k = 0 is a constant there)')
# ---------- tests that are not used in the proof: c = A1, all words, comparison with the decimal file
assert all((sum(A[i],B(0))-c[i]).has0() for i in range(20))
fa={(q[0],)+tuple(map(int,q[1:-1])):Fr(q[-1]) for q in (l.split() for l in open('../../dirk/order14/methods/lin14_s20.txt')) if q[0]!='#'}
df=max([abs((A[k[1]-1][k[2]-1] if k[0]=='a' else b[k[1]-1]).mid()-v) for k,v in fa.items()]); print('largest difference from the decimal file %.1e'%float(df))
if MODE=='perturb': A[12][4]=A[12][4]+Fr(1,10**60); A[12][3]=A[12][3]-Fr(1,10**60)
ball_A=[r[:i+1] for i,r in enumerate(A)]; tot=[0]*15; ex=[0]*15; wid=[0]*15; top=15 if MODE in ('order15','') else 14
def rec(y,q,d,l):
    r=dot(b,y)-B.of(q*Fr(1,fac(d+1))); tot[l]+=1; ex[l]+=not r.has0(); wid[l]=max(wid[l],r.r)
    if l+1<top: rec([dot(R_,y) for R_ in ball_A],q,d+1,l+1); rec([p*t for p,t in zip(c,y)],q*(d+1),d+1,l+1)
rec([B.of(1)]*20,Fr(1),0,0)
print('words of length <= 13: %d, enclosure of the residual excludes 0 for %d, largest radius %.1e; length 14: %d of %d exclude 0'%(sum(tot[:14]),sum(ex[:14]),max(wid[:14])/ball.ONE,ex[14],tot[14]))
bad=sum(ex[:15] if MODE=='order15' else ex[:14])
if bad: print('TEST FAILS'); sys.exit(1)
print('CERTIFIED [I]: real DIRK tableau, 20 stages, eta = 1, c = A1, all 16383 caterpillar conditions of order 14')
