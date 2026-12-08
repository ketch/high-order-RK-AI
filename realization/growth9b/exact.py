"""exact.py: the exact computations (over Q, or Q[k]/(m)) used in NOTES.md. Only sympy. Every assert can fail.
1. Opening I, q = t^2(t-1)^2:  t(t-1)q-(6t-3)Jq+6J^2q = 0.
2. Opening II, q = t(t-1)(t-1/2)(t-k): dim Q_2(q) <= 5 iff 18k^3-39k^2+25k-3 = 0 (k != 0); then the relation is a q+b Jq+g J^2q = 0,
   a = t(t-z), with z != 0, b(z) != 0, b(0) != 0, and dim Q_3(q) = 7.
3. Opening II, degenerate planes (NOTES, Section 5): z2 = polynomial solution of t(t-X)z2''+(t-a(t-X))z2'-n(n-a)z2 = 0 of order a+1 at 0, z1 = (t-X)z2'.
   No plane <z1',z2'> contains Jq or (t-h)q and is killed by r_7 = f(k)-a' f(1), where a' is given by r_7(Jq) = 0. Unknowns are scaled so that X = 1; the nodes 1/2, 1, k become s/2, s, ks."""
import sympy as sp
t,k,s,h,al,be,w,ap=sp.symbols('t k s h al be w ap')
J=lambda f: sp.integrate(sp.expand(f),(t,0,t))
def vec(f,d): P=sp.Poly(sp.expand(f),t); return [P.coeff_monomial(t**i) for i in range(1,d+1)]
def Q(q,n):
    L=[[q]]
    for _ in range(n): L.append([g for f in L[-1] for g in (sp.expand(t*f),J(f))])
    return sum(L,[])
q=t**2*(t-1)**2
assert sp.expand(t*(t-1)*q-(6*t-3)*J(q)+6*J(J(q)))==0
assert sp.Matrix([vec(f,6) for f in Q(q,2)]).rank()==5 and sp.Matrix([vec(f,7) for f in Q(q,3)]).rank()==6
print('1. opening I: relation holds; Q_2(q) = t^2 P_4, dim 5; Q_3(q) has dim',sp.Matrix([vec(f,7) for f in Q(q,3)]).rank())
q=sp.expand(t*(t-1)*(2*t-1)*(t-k)); cub=18*k**3-39*k**2+25*k-3
M=sp.Matrix([vec(f,6) for f in (q,t*q,t*t*q,J(q),t*J(q),J(J(q)))]); d=sp.factor(M.det()); print('2. opening II: det of Q_2(q) =',d)
assert sp.rem(d,cub,k)==0 and sp.factor(d/cub/k**2).is_number or sp.factor(sp.cancel(d/cub)).free_symbols=={k} and sp.solve(sp.cancel(d/cub),k)==[0]
assert sp.Poly(cub,k).is_irreducible
red=lambda e: sp.rem(sp.Poly(e,k,domain='QQ'),sp.Poly(cub,k,domain='QQ'))
def inv(e): return sp.Poly(e.as_expr(),k,domain='QQ').invert(sp.Poly(cub,k,domain='QQ'))
def rref(M):
    M=[[red(e) for e in r] for r in M]; r=0; piv=[]
    for c in range(len(M[0])):
        p=next((i for i in range(r,len(M)) if not M[i][c].is_zero),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; v=inv(M[r][c]); M[r]=[red((v*x).as_expr()) for x in M[r]]
        for i in range(len(M)):
            if i!=r and not M[i][c].is_zero: f=M[i][c]; M[i]=[red((x-f*y).as_expr()) for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M,piv
cols=[t*q,J(q),t*J(q),J(J(q)),t*t*q]                       # t^2 q = z tq - b0 Jq - b1 tJq - g J^2q
R,piv=rref([list(x) for x in zip(*[vec(f,6) for f in cols])]); assert piv==[0,1,2,3],piv
z,b0,b1=R[0][4],-R[1][4],-R[2][4]; bz=red((b0+b1*z).as_expr())
print('   cubic: z =',z.as_expr(),' b(z) =',bz.as_expr(),' b(0) =',b0.as_expr())
assert not z.is_zero and not bz.is_zero and not b0.is_zero
r3=len(rref([vec(f,7) for f in Q(q,3)])[1]); print('   dim Q_3(q) =',r3); assert r3==7
print('3. degenerate planes, opening II')
def plane(a,n):

    cs=sp.symbols('c0:%d'%(n+1)); f=sum(cs[j]*t**j for j in range(a+1,n+1))
    e=sp.Poly(sp.expand(t*(t-1)*sp.diff(f,t,2)+(t-a*(t-1))*sp.diff(f,t)-n*(n-a)*f),t).coeffs()
    S=sp.solve(e+[cs[n]-1],cs[a+1:],dict=True); assert len(S)==1
    z2=sp.expand(f.subs(S[0])); z1=sp.expand((t-1)*sp.diff(z2,t)); g=n*(n-a)
    assert sp.expand(t*sp.diff(z1,t)-a*z1-g*z2)==0 and z2.subs(t,1)!=0 and z1.subs(t,1)==0 and sp.degree(z2,t)==n
    assert sp.Poly(z1,t).monoms()[-1][0]==a and sp.Poly(z2,t).monoms()[-1][0]==a+1
    return sp.diff(z1,t),sp.diff(z2,t)
Qs=t*(t-s)*(2*t-s)*(t-w)                                    # w = k s
for a in range(2,6):
    y1,y2=plane(a,6); N7=[sp.expand(f.subs(t,w)-ap*f.subs(t,s)) for f in (y1,y2,J(Qs))]
    for nm,v,gens in (('Jq',J(Qs),(w,s)),('(t-h)q',sp.expand((t-h)*Qs),(h,w,s))):
        eq=[x for x in sp.Poly(sp.expand(v-al*y1-be*y2),t).coeffs()]
        u=sp.symbols('u'); G0=sp.groebner(eq+[1-u*s*w*(s-w)],u,al,be,*gens,order='grevlex')
        G=sp.groebner(eq+N7+[1-u*s*w*(s-w)],u,ap,al,be,*gens,order='grevlex')
        print('   a=%d, %-6s in the plane: %s;  and r_7 kills the plane: %s'%(a,nm,'impossible' if G0.exprs==[1] else 'possible (control)','impossible' if G.exprs==[1] else 'POSSIBLE'))
        assert G.exprs==[1]
print('all asserts passed')
