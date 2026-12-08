"""closure_test.py [M]: test of Lemmas 2 and 3 of NOTES.md modulo P = 101. For a space S of polynomials and a length L, Y = Q_(L-1)(S), X = Q_L(S):
the closure is the span of all f in X^* with f((t-c)y) = 0, f(Jy) in (span found so far), y in Y, over all nodes c in F_P."""
P=101; N=16; inv=[0]+[pow(i,-1,P) for i in range(1,P)]
J=lambda f:[0]+[f[i]*inv[i+1]%P for i in range(N-1)]
def T(f): assert f[-1]==0; return [0]+f[:-1]
def rref(M,n):
    M=[list(r) for r in M]; r=0; piv=[]
    for c in range(n):
        p=next((i for i in range(r,len(M)) if M[i][c]%P),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; k=inv[M[r][c]%P]; M[r]=[x*k%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: k=M[i][c]; M[i]=[(x-k*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    return M[:r],piv
def null(M,n):
    R,piv=rref(M,n); out=[]
    for f in range(n):
        if f not in piv:
            v=[0]*n; v[f]=1
            for r,p in zip(R,piv): v[p]=-r[f]%P
            out.append(v)
    return out
def Q(S,L):
    B,_=rref(S,N)
    for _ in range(L): B,_=rref(B+[T(f) for f in B]+[J(f) for f in B],N)
    return B
def closure(S,L):
    Y=Q(S,L-1); X,piv=rref(Q(S,L),N); n=len(X); co=lambda f:[f[p] for p in piv]; I=[co(f) for f in Y]; Tt=[co(T(f)) for f in Y]; Jj=[co(J(f)) for f in Y]; Phi=[]
    while True:
        d=len(Phi); new=list(Phi)
        for c in range(P):
            E=[]
            for a in range(len(Y)):
                E.append([(Tt[a][i]-c*I[a][i])%P for i in range(n)]+[0]*d); E.append(Jj[a]+[-sum(x*y for x,y in zip(g,I[a]))%P for g in Phi])
            new=rref(new+[v[:n] for v in null(E,n+d)],n)[0]
        if len(new)==d or len(new)==n: return len(new),n
        Phi=new
def der(f): return [(i+1)*f[i+1]%P for i in range(N-1)]+[0]
def special(a,n,e,x):      # u = t^a(1+..), degree a+n, t(t-x)u''+(l0+l1 t)u'+c u = 0, exponents (0,a) at 0, (0,e) at x
    l0=(a-1)*x%P; l1=((1-e)*x-l0)*inv[x]%P; c=-((a+n)*(a+n-1)+l1*(a+n))%P; u=[0]*N; u[a]=1
    for j in range(a,a+n):  # coefficient of t^j: (j(j-1)+l1 j+c)u_j + (-x(j+1)j+l0(j+1))u_(j+1) = 0
        k=(-x*(j+1)*j+l0*(j+1))%P; u[j+1]=-(j*(j-1)+l1*j+c)*u[j]*inv[k]%P
    r=[0]*N
    return u
print('Lemma 2: v = u\'\', dim Q_2(v); (closure, dim Q_3)')
for a,n,e in ((3,2,5),(3,3,1),(4,2,4),(3,2,0),(5,1,1),(3,3,7),(4,2,-9)):
    v=der(der(special(a,n,e%P,7))); print('  order',a,'degree',a+n,'e',e,' dim Q_2',len(Q([v],2)),' length 2:',closure([v],2),' length 3:',closure([v],3))
v=[0]*N; v[2]=1; v[5]=3; print('  t^2+3t^5: dim Q_2',len(Q([v],2)),' length 3:',closure([v],3)); v=[0]*N; v[3]=1; print('  t^3: length 2:',closure([v],2))
print('Lemma 3: planes, dim Q_1, dim Q_2; length 2, length 3')
for a,nn in ((2,4),(2,6),(3,6)):      # exponents (0,0) at x
    x=7; z=[0]*N; z[nn]=1
    for j in range(nn-1,a,-1): z[j]=x*(j+1)*(j-a)*z[j+1]*inv[(j*(j-a)-nn*(nn-a))%P]%P
    z1=[(x*p-q)%P for p,q in zip(der(z),T(der(z)))]; S=[der(z1),der(z)]; print('  exponents (0,0), order',a,'degree',nn,len(Q(S,1)),len(Q(S,2)),closure(S,2),closure(S,3))
for a,n,e,c in ((4,2,4,0),(4,2,4,7),(3,3,2,0),(3,3,5,7)):     # planes <(t-c)v, Jv>, v special
    u=special(a,n,e,7); w=der(u); v=der(w); S=[[(p-c*q)%P for p,q in zip(T(v),v)],w]; print('  <(t-c)v,Jv>, e',e,'c',c,len(Q(S,1)),len(Q(S,2)),closure(S,2),closure(S,3))
v=[0,1,4,9,3,7]+[0]*(N-6); print('generic v: dim Q_2',len(Q([v],2)),closure([v],3))
