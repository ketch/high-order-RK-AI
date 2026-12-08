"""equal_count.py FILE STAGES ORDER [DIGITS TOL]
Test of Section 2.2 of the notes and of the transfer of the proof to other orders p = 2q with n = 5q-11 stages.
All spaces are computed from the definitions. FILE: 'a i j x', 'b i x' (decimals, mpmath) or, if the name contains _F<P>_, residues
modulo P with 'c i x', 'eta i x'. A column is a pair (entries at the n stages, coefficients of its polynomial).
T_k(s): columns of E_k that vanish on 1..s. Primes: the reflected method. Z = A^2-CA+AC."""
import sys,re
fn=sys.argv[1]; n=int(sys.argv[2]); p=int(sys.argv[3]); q=p//2; EQ=n==5*q-11 and p==2*q
if not EQ: q=8        # other methods: only the structure of Lemmas 4 and 10 at each end, with the indices of order 16
m=re.search(r'_F(\d+)_',fn)
if m:
    P=int(m.group(1)); red=lambda x:x%P; inv=lambda x:pow(x,-1,P); conv=lambda s:int(s)%P; zero=lambda x:x%P==0; size=lambda x:int(x%P!=0)
else:
    from mpmath import mp,mpf
    mp.dps=int(sys.argv[4]); TOL=mpf(sys.argv[5]); red=lambda x:x; inv=lambda x:1/mpf(x); conv=mpf; zero=lambda x:abs(x)<=TOL; size=abs
gap=[None,None]
def note(v,acc):
    if m: return
    if acc: gap[0]=v if gap[0] is None else min(gap[0],v)
    else: gap[1]=v if gap[1] is None else max(gap[1],v)
d={}
for l in open(fn):
    w=l.split()
    if w and w[0] in ('a','b','c','eta'): d[(w[0],)+tuple(map(int,w[1:-1]))]=conv(w[-1])
Z0=conv('0'); O1=conv('1')
A=[[d.get(('a',i,j),Z0) for j in range(1,n+1)] for i in range(1,n+1)]; b=[d.get(('b',i),Z0) for i in range(1,n+1)]
if m: c=[d.get(('c',i),Z0) for i in range(1,n+1)]; eta=[d.get(('eta',i),Z0) for i in range(1,n+1)]
else: c=[sum(r) for r in A]; eta=[O1]*n
D=q+6                                  # coefficients t^0..t^(D-1)
class End:
    def __init__(s,A,c,eta): s.A,s.c,s.eta=A,c,eta
    def mA(s,v): return [red(sum((s.A[i][j]*v[j] for j in range(i)),Z0)) for i in range(n)]+[Z0]+[red(v[n+j]*inv(j+1)) for j in range(D-1)]
    def mC(s,v): return [red(s.c[i]*v[i]) for i in range(n)]+[Z0]+v[n:n+D-1]
    def Z(s,v): a,c_=s.mA(v),s.mC(v); return comb([(1,s.mA(a)),(-1,s.mC(a)),(1,s.mA(c_))])
def comb(L): return [red(sum(f*v[i] for f,v in L)) for i in range(n+D)]
def ech(V,order):
    """echelon form along the list of coordinates; returns [(coordinate, vector)]"""
    V=[v[:] for v in V]; out=[]
    if not m: V=[[x/s for x in v] for v in V for s in [max(abs(y) for y in v)] if s>TOL]   # rounding noise is not scaled up
    for i in order:
        if not V: break
        j=max(range(len(V)),key=lambda a:size(V[a][i])); x=V[j][i]
        if zero(x): note(size(x),0); continue
        note(size(x),1); w=V.pop(j); iv=inv(x); w=[red(iv*y) for y in w]; out.append((i,w)); N=[]
        for v in V:
            f=v[i]; u=[red(y-f*z) for y,z in zip(v,w)]; u[i]=Z0
            s=max(size(y) for y in u)
            if not zero(s): N.append(u if m else [y/s for y in u])
            else: note(s,0)
        V=N
    return out
ST=list(range(n)); ALL=list(range(n+D))
def build(e,KM):
    one=e.eta+[O1]+[Z0]*(D-1); Cp=[one]; F={0:[],1:[]}; E={}
    for k in range(KM): Cp.append(e.mC(Cp[-1]))
    for k in range(2,KM+1):
        v=comb([(1,e.mA(Cp[k-1])),(-inv(k) if m else -O1/k,Cp[k])])
        F[k]=ech(F_v(F[k-1])+[e.mA(x) for x in F_v(F[k-1])]+[e.mC(x) for x in F_v(F[k-1])]+[v],ST)
    for k in range(0,KM+1): E[k]=ech(F_v(F[k])+Cp[:k+1],ST)
    return F,E
def F_v(F): return [w for _,w in F]
piv=lambda B:[i+1 for i,_ in B]
T=lambda E,k,s:[w for i,w in E[k] if i+1>s]
rank=lambda V,order=ST:len(ech(V,order)) if V else 0
L=End(A,c,eta); R=End([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)],[red(1-x) for x in reversed(c)],list(reversed(b)))
bA=[red(sum((b[i]*A[i][j] for i in range(n)),Z0)-b[j]*(1-c[j])) for j in range(n)]; print(fn.split('/')[-1],' n, p, q =',n,p,q,' bA = b(1-C):',all(zero(x) for x in bA))
X={'L':(L,)+build(L,q),'R':(R,)+build(R,q)}
def structure(s0):
    e,F,E=X[s0]; nz=lambda v:not zero(max(size(y) for y in v[:n])/max(size(y) for y in v0)); g=lambda x:mp.nstr(x,6)
    print('END',s0,' dim F_k, k=2..8:',[len(F[k]) for k in range(2,9)],' ze_7, ze_8 =',piv(F[7])[-1],piv(F[8])[-1],' dim T_5(11), T_6(11..14), T_7(13..17):',len(T(E,5,11)),[len(T(E,6,s)) for s in range(11,15)],[len(T(E,7,s)) for s in range(13,18)])
    for v in T(E,5,11):
        v0=[mpf(1)]; Q2=[v,e.mC(v),e.mC(e.mC(v)),e.mA(v),e.mC(e.mA(v)),e.mA(e.mA(v))]; o,u=Q2[3],Q2[5]
        print('  v in T_5(11): dim Q_2(v0) =',rank([[Z0]*n+x[n:] for x in Q2],ALL),'; nonzero: Zv',nz(e.Z(v)),' ZAv',nz(e.Z(o)),' ZCv',nz(e.Z(e.mC(v))))
        print('  nodes 12..18:',[g(x) for x in e.c[11:18]]); print('  nonzero a_ij, 12 <= j < i <= 16:',[(i,j) for i in range(13,17) for j in range(12,i) if not zero(e.A[i-1][j-1])],'; Av nonzero at',[i for i in range(12,17) if not zero(o[i-1])],'; A^2v nonzero at',[i for i in range(12,18) if not zero(u[i-1])])
if not EQ:
    for s0 in 'LR':
        if len(X[s0][1][7])==9 and len(X[s0][1][8])==11: structure(s0)
        else: print('END',s0,' dim F_k, k=2..8:',[len(X[s0][1][k]) for k in range(2,9)],' (not 5, 7, 9, 11)')
for s0,o in (('L','R'),('R','L')) if EQ else ():
    e,F,E=X[s0]; e2,F2,E2=X[o]
    print('END',s0,' dim F_k, k=2..%d:'%q,[len(F[k]) for k in range(2,q+1)],' Piv F_%d'%(q-1),piv(F[q-1]),' Piv F_%d'%q,piv(F[q]))
    # 2.2
    ok1=all(len(T(E,q,s))==3*q-4-s+sum(x>n-s for x in piv(F2[q-1])) for s in range(1,n))
    ok2=all(len(T(E,q-1,s))==3*q-7-s+sum(x>n-s for x in piv(F2[q])) for s in range(1,n))
    print('  2.2, all s: dim T_q(s)',ok1,' dim T_(q-1)(s)',ok2)
    for j in (q-2,q-3):                # Ann(hat-E_j): rows bw, |w| <= j, are the reversed columns of E'_j
        rows=[list(reversed(w[:n])) for w in F_v(E2[j])]; good=True
        for s in range(0,n):
            r=rank([[Z0]*s+w[s:]+[Z0]*D for w in rows]); dim=(n-s)-r
            good&=dim==n-len(E[j])-s+len(T(E2,j,n-s)) if len(E[j])==len(E2[j]) else dim==n-len(E2[j])-s+len(T(E2,j,n-s))
        print('  2.2, all s: Ann(hat-E_%d)'%j,good)
    en=[Z0]*(n-1)+[O1]+[Z0]*D; B=F_v(E[q]); print('  e_n in E_q:',rank(B+[en])==len(B))
    # transfer, index shift 3 per q: T_(q-3)(3q-13), T_(q-2)(3q-11), W = T_(q-1)(3q-9)
    print('  ze_q = %d;  needed for Lemma 4: <= 3q-11 = %d;  needed for (T): <= 2q-3 = %d;  ze_(q-1) = %d, needed <= 3q-13 = %d'%(piv(F[q])[-1],3*q-11,2*q-3,piv(F[q-1])[-1],3*q-13))
    nz=lambda v:not zero(max(size(y) for y in v[:n]))
    for v in T(E,q-3,3*q-13):
        Q2=[v,e.mC(v),e.mC(e.mC(v)),e.mA(v),e.mC(e.mA(v)),e.mA(e.mA(v))]
        print('  v in T_%d(%d): dim Q_2(v0) = %d; nonzero: Zv %s, ZAv %s, ZCv %s'%(q-3,3*q-13,rank([[Z0]*n+x[n:] for x in Q2],ALL),nz(e.Z(v)),nz(e.Z(e.mA(v))),nz(e.Z(e.mC(v)))))
    print('  dim T_%d(%d) = %d (Proposition 5: 1);  dim T_%d(%d) = %d (Prop. 9: 1);  dim T_%d(%d) = %d (Cor. 6(c): 0)'%(q-2,3*q-11,len(T(E,q-2,3*q-11)),q-3,3*q-13,len(T(E,q-3,3*q-13)),q-1,3*q-7,len(T(E,q-1,3*q-7))))
    Zs=[e.Z(x) for x in F_v(E[q-1])]; Zs=[x for x in Zs if nz(x)]; Ze=ech(Zs,ST) if Zs else []
    print('  Cor. 6(a): columns of ZE_%d that vanish on 1..%d: dim %d; bound 7-q+dim T\'_%d(%d) = %d'%(q-1,3*q-8,sum(i+1>3*q-8 for i,_ in Ze),q-2,2*q-3,7-q+len(T(E2,q-2,2*q-3))))
    W=T(E,q-1,3*q-9); cols=[en]+[y for w in W for y in (w,e.mC(w),e.mA(w))]
    print('  W = T_%d(%d): dim %d, dim ZW = %d, dim ZAW = %d, rank(e_n,W,CW,AW) = %d of %d;  bound for ZAW: 8-q+dim T\'_%d(%d) = %d'%(q-1,3*q-9,len(W),rank([x for x in map(e.Z,W) if nz(x)]),rank([x for x in (e.Z(e.mA(w)) for w in W) if nz(x)]),rank(cols),len(cols),q-3,2*q-5,8-q+len(T(E2,q-3,2*q-5))))
if not m: print('smallest accepted / largest rejected entry:',mp.nstr(gap[0],3),mp.nstr(gap[1],3))
