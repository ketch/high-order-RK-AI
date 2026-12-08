# small_checks.py: the exact computations used in NOTES.md (sympy, rational arithmetic, a few seconds)
import sympy as sp
t,k=sp.symbols('t k'); J=lambda f: sp.expand(sp.integrate(sp.expand(f),(t,0,t)))
# (1) K = t L, L of degree 7 orthogonal to P_6 for t(1-t)
s=sp.symbols('s0:8'); L=sum(s[i]*t**i for i in range(8))
sol=sp.solve([sp.integrate(sp.expand(L*t*(1-t)*t**j),(t,0,1)) for j in range(7)]+[s[0]-1],s,dict=True)[0]
K=sp.Poly(sp.expand(t*L.subs(sol)),t); print('(1) K =',K.as_expr()); assert all(K.coeff_monomial(t**j)!=0 for j in range(1,9))
print('(2) gcd(K, JK) =',sp.gcd(K.as_expr(),J(K.as_expr())),'  (must be a power of t)')
def Q2(q): return [q,sp.expand(t*q),sp.expand(t*t*q),J(q),sp.expand(t*J(q)),J(J(q))]
def mat(P,n): return sp.Matrix([[sp.Poly(p,t).coeff_monomial(t**j) for j in range(1,n+1)] for p in P])
# (3) opening I: Q_2(q) for q = t^2(t-1)^2
M=mat(Q2(sp.expand(t**2*(t-1)**2)),6); print('(3) I: dim Q_2(q) =',M.rank(),', kernel (functional on t..t^6):',[list(v) for v in M.nullspace()])
# (4) opening II: q = t(t-1)(t-1/2)(t-k)
q=sp.expand(t*(t-1)*(t-sp.Rational(1,2))*(t-k)); M=mat(Q2(q),6); d=sp.factor(M.det()); print('(4) II: det Q_2(q) =',d)
xi,th=sp.symbols('xi theta')
for f,_ in sp.factor_list(d,k)[1]:
    F=sp.Poly(f,k); print('    factor',f)
    if F.degree()==1:
        r=sp.solve(f,k)[0]; print('      k =',r,'rank',M.subs(k,r).rank(),[list(v) for v in M.subs(k,r).nullspace()]); continue
    # functional rho killing Q_2(q) modulo F: cofactors of a row
    for row in range(6):
        N=M.copy(); N.row_del(row); co=[sp.rem(sp.expand((-1)**j*N.extract(list(range(5)),[c for c in range(6) if c!=j]).det()),f,k) for j in range(6)]
        if any(c!=0 for c in co): break
    print('      rank 5; rho(t^j), j = 1..6:',co)
    a=[co[j]/sp.factorial(j+1) for j in range(6)]   # a_j = rho(t^j)/j!
    # (j+1-theta) a_j = xi a_{j-1}, j = 2..6: linear in (theta a_j + xi a_{j-1}) = (j+1) a_j : 3x3 minors must vanish
    R=sp.Matrix([[a[j-1],a[j-2],(j+1)*a[j-1]] for j in range(2,7)])
    for rows in ([0,1,2],[1,2,3],[2,3,4]):
        m=sp.rem(sp.expand(R.extract(rows,[0,1,2]).det()),f,k); print('      minor',rows,':',m,' resultant with the factor:',sp.resultant(m,f,k) if m!=0 else 0)
# (5) the cubic: theta and xi from the rows j = 2, 3 of  theta a_j + xi a_{j-1} = (j+1) a_j, as elements of Q[k]/(F)
F=18*k**3-39*k**2+25*k-3
def inv(u): s_,_,g=sp.gcdex(sp.Poly(u,k),sp.Poly(F,k)); assert g.degree()==0; return (s_.as_expr()/g.as_expr())
red=lambda e: sp.rem(sp.expand(e),F,k)
D=red(a[1]*a[1]-a[2]*a[0]); Di=inv(D)
theta=red(Di*red(3*a[1]*a[1]-4*a[2]*a[0])); xi_=red(Di*red(a[1]*4*a[2]-a[2]*3*a[1]))
print('(5) cubic: theta =',theta,', xi =',xi_,'; all a_j nonzero:',all(sp.rem(x,F,k)!=0 for x in a),'; F irreducible:',sp.Poly(F,k).is_irreducible)
for j in range(2,7): assert red((j+1-theta)*a[j-1]-xi_*a[j-2])==0
print('    theta+1 mod F =',red(theta+1))
