"""ladder.py P  : Section 3 of the notes on the level of functionals, by enumeration modulo P (no case distinction of the notes is used).
A row r is represented by nu_j(r) = r(t^j)/j!. A new row r of order k (orthogonal to F_k), ending at a new stage with node y, after rows r_1,..,r_m of order k-1:
   rA = sum la_i r_i,  r(C-y) = sum mu_i r_i,  nu_j(rA) = nu_(j+1)(r),  nu_j(r(C-y)) = (j+1)nu_(j+1)(r)-y nu_j(r)   (j = 1..k-1),
   r(K) = 0 if k = 8, and (D): mu_m = 0 if y is the node of the last row. Solutions modulo the earlier rows of order k are counted.
(1) 3.4, ze_7 = 10: all functionals psi of order 7, all rows f12, f13, f14 of order 8.
(2) 3.2 (b): q_9 = 0, openings I and II: all rows f (order 7, stage 10), g11, g12 (order 8).
(3) The same openings at order 14 (24 stages): rows of order 7 kill K7 = tL, L of degree 6 orthogonal to P_5 for t(1-t); all rows f, f11 of order 7
    at the stages 10, 11. None with f11 means ze_7 <= 11."""
import sys
from math import factorial
P=int(sys.argv[1]); inv=lambda a:pow(a%P,-1,P); fac=[factorial(i)%P for i in range(12)]
K=[0,1,-35,385,-1925,5005,-7007,5005,-1430]
def rref(M,n):
    M=[[x%P for x in r] for r in M]; piv=[]; r=0
    for c in range(n):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; iv=inv(M[r][c]); M[r]=[x*iv%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    return M[:r],piv
def null(M,n):
    R,p=rref(M,n); out=[]
    for f in range(n):
        if f not in p:
            v=[0]*n; v[f]=1
            for r,c in zip(R,p): v[c]=-r[f]%P
            out.append(v)
    return out
KILL={8:K}            # order of the rows -> polynomial that they kill
def new(rows,k,y,old):
    """rows: list of (nu[1..k-1] as dict list index 0 unused, node or None); old: earlier rows of order k as (index in rows, la, mu wrt own node).
    returns basis of solutions (la, mu, nu_1, ..) modulo old rows: list of (la, mu, nu[1..k])"""
    m=len(rows); n=2*m+1                  # unknowns la, mu, s = nu_1(r)
    nu=lambda j:([rows[i][0][j-1] for i in range(m)]+[0]*m+[0]) if j>=2 else [0]*(2*m)+[1]       # nu_j(r) as a linear form
    E=[]
    for j in range(1,k): E.append([((j+1)*a-y*b-c)%P for a,b,c in zip(nu(j+1),nu(j),[0]*m+[rows[i][0][j] for i in range(m)]+[0])])
    if k in KILL: E.append([sum(fac[j]*KILL[k][j]*nu(j)[i] for j in range(1,k+1))%P for i in range(n)])
    if rows[-1][1] is not None and rows[-1][1]==y: E.append([0]*(2*m-1)+[1,0])
    S=null(E,n); triv=[]
    for i,la,mu in old:
        mu2=mu[:]; mu2[i]=(mu2[i]+rows[i][1]-y)%P; triv.append(la+mu2+[rows[i][0][1]])
    R,p=rref(triv,n) if triv else ([],[])
    out=[]; cur=R; rk=len(R)
    for v in S:
        c2,_=rref(cur+[v],n)
        if len(c2)>rk: cur,rk=c2,len(c2); out.append((v[:m],v[m:2*m],[0]+[sum(a*b for a,b in zip(nu(j),v))%P for j in range(1,k+1)]))
    return out
def poly(nu): return 'nu='+str([x for x in nu[1:]])
def pad(x,m): return x+[0]*(m-len(x))
if len(sys.argv)<3 or '1' in sys.argv[2]:
    n12=n13=n14=0; kinds={}
    for xi in range(P):
        for th in range(P):
            # a_0..a_7 with (j+1-th)a_j = xi a_(j-1), f12(K) = sum_{j=1..8} j! a_(j-1) K_j = 0
            E=[[0]*8 for _ in range(8)]
            for j in range(1,8): E[j-1][j]=(j+1-th)%P; E[j-1][j-1]=(E[j-1][j-1]-xi)%P
            E[7]=[fac[j]*K[j]%P for j in range(1,9)]
            N=null(E,8); sols=[]
            if len(N)==1: sols=N
            elif len(N)==2: sols=[N[1]]+[[(a+u*b)%P for a,b in zip(*N)] for u in range(P)]
            elif len(N)>2: raise SystemExit('larger solution space')
            for a in sols:
                if not any(a[1:]): continue
                n12+=1; psi=([0]+a[1:],None); f12=([0]+a,xi); rows=[psi,f12]; old=[(1,[1,0],[th,0])]; hit=False
                for y in range(P):
                    for la,mu,nu in new(rows,8,y,old):
                        n13+=1; i=next(j for j in range(8) if a[j]); key='xi=0' if xi==0 else 'xi!=0'; key+=', first nonzero a_i: i=%d, theta=%s, y=%s, la_f12=%s, mu_f12=%d'%(i,th if th<9 else 'other','0' if y==0 else 'xi' if y==xi else 'other','0' if la[1]==0 else '!=0',mu[1]*inv(la[1])%P if la[1] else mu[1]); 
                        if y==xi!=0:
                            ev=sum(K[j]*xi**j for j in range(1,9))%P; ie=sum(K[j]*pow(xi,j+1,P)*inv(j+1) for j in range(1,9))%P; key+=' [K(xi)=%d, JK(xi)=%d mod P]'%(ev,ie)
                        kinds[key]=kinds.get(key,0)+1
                        rows3=rows+[(nu[:9],y)]; old3=[(1,[1,0,0],[th,0,0]),(2,pad(la,3),pad(mu,3))]
                        for y2 in range(P): n14+=len(new(rows3,8,y2,old3))
    print('(1) P = %d: pairs (psi,f12) that kill K: %d;  with f13: %d;  with f13 and f14: %d'%(P,n12,n13,n14))
    for k,v in kinds.items(): print('     f13:',k,' x',v)
if len(sys.argv)<3 or '2' in sys.argv[2]:
    h=inv(2); trim=lambda f:f+[0]*(8-len(f)); J=lambda f:trim([0]+[f[i]*inv(i+1)%P for i in range(7)]); X=lambda f:trim([0]+f[:7])
    def mul(a,b): r=[0]*8; [r.__setitem__(i+j,(r[i+j]+x*y)%P) for i,x in enumerate(a) for j,y in enumerate(b) if x*y]; return r
    ops=[('I',None,mul([0,0,1],[1,-2,1]))]+[('II',k,mul(mul([0,1],[-1,1]),mul([-h,1],[-k,1]))) for k in range(2,P)]
    res={}
    for op,k,q in ops:
        Q=[q,X(q),X(X(q)),J(q),X(J(q)),J(J(q))]; N=null([[f[j] for j in range(1,7)] for f in Q],6)       # functionals on t..t^6 that kill Q_2(q)
        if not N: continue
        assert len(N)==1; rho=([0]+[N[0][j]*inv(fac[j+1])%P for j in range(6)],None); res[op]=res.get(op,[0,0,0,0]); res[op][0]+=1
        for x10 in range(P):
            F=new([rho],7,x10,[]); assert len(F)<=1 or True
            for lf,mf,nf in (F if len(F)<2 else F):
                res[op][1]+=1; f=(nf,x10); fq=sum(fac[j]*nf[j]*q[j] for j in range(1,8))%P
                for x11 in range(P):
                    for lg,mg,ng in new([f],8,x11,[]):
                        res[op][2]+=1; key=op+': f(t)..f(t^4)/j! = %s, c10=%s, c11=%s, f(q)=%d'%(nf[1:5] if x10==0 or op=='II' else ['*' if z else 0 for z in nf[1:5]],x10 if x10==0 else '!=0',x11 if x11==0 else '!=0',fq); res[key]=res.get(key,0)+1
                        g=(ng,x11)
                        for x12 in range(P): res[op][3]+=len(new([f,g],8,x12,[(1,[1*lg[0],0],[mg[0],0])]))
    print('(2) P = %d: [openings with dim Q_2(q) = 5, rows f, with g11, with g12]:'%P)
    for k_,v in res.items(): print('    ',k_,v)
if len(sys.argv)<3 or '3' in sys.argv[2]:
    from fractions import Fraction as Fr
    def Kq(d):              # t L, L of degree d-1 orthogonal to P_(d-2) for t(1-t), L(0) = 1
        mom=lambda m:Fr(1,(m+2)*(m+3)); n=d-1; A=[[mom(i+j) for i in range(1,n+1)]+[-mom(j)] for j in range(n)]
        for c in range(n):
            i=next(i for i in range(c,n) if A[i][c]); A[c],A[i]=A[i],A[c]; A[c]=[x/A[c][c] for x in A[c]]
            for i in range(n):
                if i!=c: A[i]=[x-A[i][c]*y for x,y in zip(A[i],A[c])]
        return [0,1]+[int(A[i][n]) for i in range(n)]
    assert Kq(8)==K; KILL={7:Kq(7)}; res={}
    for op,k,q in ops:
        Q=[q,X(q),X(X(q)),J(q),X(J(q)),J(J(q))]; N=null([[f[j] for j in range(1,7)] for f in Q],6)
        if not N: continue
        rho=([0]+[N[0][j]*inv(fac[j+1])%P for j in range(6)],None); r=res.setdefault(op,[0,0,0]); r[0]+=1
        for x10 in range(P):
            for lf,mf,nf in new([rho],7,x10,[]):
                r[1]+=1
                for x11 in range(P): r[2]+=len(new([rho,(nf,x10)],7,x11,[(1,[lf[0],0],[mf[0],0])]))
    print('(3) P = %d, order 14, K7 = %s: [openings with q_9 = 0 possible, rows f, pairs f, f11]:'%(P,KILL[7]),res)
