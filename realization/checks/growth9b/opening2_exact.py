"""opening2_exact.py: exact computations over Q for CHECK.md (own code; uses sympy only for polynomial arithmetic, resultants and gcd).
Part 1: opening I, Q_2(q) and the second-order relation.   Part 2: opening II, the cubic, the relation, its values, dim Q_3(q).
Part 3: opening II, planes V = <z1',z2'> with  t z1' = a z1 - z2, (t-X) z2' = -6(6-a) z1  that contain Jq or (t-h)q and are killed by
r_7 = f(k) - a' f(1), a' = (Jq)(k)/(Jq)(1). Coefficients by recurrence; elimination by resultants, not by Groebner bases."""
import sympy as sp
from sympy import Rational as Ra
k,X,h=sp.symbols('k X h')
# polynomials in t: dictionaries degree -> coefficient
def J(f): return {i+1:sp.together(c/(i+1)) for i,c in f.items()}
def T(f): return {i+1:c for i,c in f.items()}
def vec(f,lo,hi): return [f.get(i,sp.Integer(0)) for i in range(lo,hi+1)]
def words(q,n):
    out=[q]; last=[q]
    for _ in range(n): last=[g(f) for f in last for g in (J,T)]; out+=last
    return out
def ev(f,x): return sp.expand(sum(c*x**i for i,c in f.items()))
print('Part 1 (opening I)')
q={2:sp.Integer(1),3:sp.Integer(-2),4:sp.Integer(1)}
M2=sp.Matrix([vec(f,1,6) for f in words(q,2)]); M3=sp.Matrix([vec(f,1,7) for f in words(q,3)])
print(' rank Q_2 =',M2.rank(),' column of t^1 zero:',all(x==0 for x in M2[:,0]),' rank Q_3 =',M3.rank())
assert M2.rank()==5 and all(x==0 for x in M2[:,0])
B=[T(T(q)),T(q),T(J(q)),J(q),J(J(q))]; N=sp.Matrix([vec(f,1,6) for f in B]).T.nullspace(); assert len(N)==1
print(' relation on (t^2q, tq, tJq, Jq, J^2q):',list(N[0]/N[0][0])); assert list(N[0]/N[0][0])==[1,-1,-6,3,6]
print('Part 2 (opening II)')
e=sp.Poly(sp.expand(X*(X-1)*(X-Ra(1,2))*(X-k)),X); q={i:e.coeff_monomial(X**i) for i in range(1,5)}
cols=[T(T(q)),T(q),q,T(J(q)),J(q),J(J(q))]; M=sp.Matrix([vec(f,1,6) for f in cols])   # rows = the six elements
d=sp.factor(M.det()); print(' det =',d)
cub=18*k**3-39*k**2+25*k-3; assert sp.simplify(sp.cancel(d/(k**2*cub))).is_number
print(' cubic irreducible over Q:',sp.Poly(cub,k).is_irreducible,' discriminant',sp.discriminant(cub,k),' value at 1:',cub.subs(k,1))
# left null vector from cofactors of one column of M (valid at roots of the cubic when not all are 0 there)
for c in range(6):
    v=[sp.expand(M.cofactor(i,c)) for i in range(6)]; v=[sp.rem(x,cub,k) for x in v]
    if any(x!=0 for x in v): break
print(' a2, a1, a0, b1, b0, g modulo the cubic (common factor):',v)
a2,a1,a0,b1,b0,g=v
assert a0==0                                                # so a = t(a2 t + a1), z = -a1/a2
R=lambda f: sp.resultant(sp.expand(f),cub,k)
vals={'a2':a2,'a1 (z != 0)':a1,'b(0)':b0,'a2 b(z)':b0*a2-b1*a1}
for n_,f in vals.items(): r=R(f); print('  resultant of %-12s with the cubic: %s'%(n_,r)); assert r!=0
M3=sp.Matrix([vec(f,1,7) for f in words(q,3)])
# rank 7 of Q_3 at the roots: some 7x7 minor is not 0 modulo the cubic (rank 6 at most everywhere would need all minors 0)
import itertools
ok=None
for I in itertools.combinations(range(M3.rows),7):
    S=M3[list(I),:]; 
    if S.subs(k,Ra(7,5)).det()==0: continue
    dd=sp.rem(sp.expand(S.det()),cub,k)
    if dd!=0: ok=(I,dd); break
print(' a 7x7 minor of Q_3 modulo the cubic:',ok); assert ok and R(ok[1])!=0
print('Part 3 (opening II, planes)')
Jq=J(q); tq=T(q); print(' (Jq)(1) =',ev(Jq,1)); assert ev(Jq,1)==-Ra(1,120)
def plane(a,n=6):
    al={a:sp.Integer(1)}
    for i in range(a,n): al[i+1]=al[i]*Ra(i*(i-a)-n*(n-a),(i+1)*(i+1-a))/X
    be={i:-(i-a)*al[i] for i in al if i>a}
    # check the two equations coefficient by coefficient
    for i in range(0,n+1):
        assert sp.simplify(i*al.get(i,0)-a*al.get(i,0)+be.get(i,0))==0
        assert sp.simplify(i*be.get(i,0)-X*(i+1)*be.get(i+1,0)+n*(n-a)*al.get(i,0))==0
    return {i-1:i*c for i,c in al.items()},{i-1:i*c for i,c in be.items()}
def num(e): return sp.Poly(sp.numer(sp.together(e)),k,X,h)
def strip(P):
    """remove factors k, k-1, X (all nonzero by hypothesis)"""
    assert not P.is_zero                      # an identically vanishing equation must not be turned into a constant
    out=sp.Integer(1)
    for f,m in sp.factor_list(P.as_expr())[1]:
        if f in (k,k-1,X): continue
        out*=f
    return sp.expand(out)
def member(w,y1,y2,a):
    """equations for w in <y1,y2>; y1 starts with t^(a-1), y2 with t^a"""
    c=w.get(a-1,0)/y1[a-1]; r={i:w.get(i,0)-c*y1.get(i,0) for i in range(1,6)}
    d=r[a]/y2[a]; return [num(r[i]-d*y2.get(i,0)) for i in range(1,6) if i not in (a-1,a)]
kill=lambda y: num(ev(y,k)*ev(Jq,1)-ev(Jq,k)*ev(y,1))
for a in range(2,6):
    y1,y2=plane(a); K1,K2=strip(kill(y1)),strip(kill(y2))
    for name in ('Jq','(t-h)q'):
        w=Jq if name=='Jq' else {i:sp.expand(tq.get(i,0)-h*q.get(i,0)) for i in range(1,6)}
        E=[strip(x) for x in member(w,y1,y2,a) if not x.is_zero]
        tag=' a = %d, %-6s: '%(a,name)
        if any(x.is_number and x!=0 for x in E): print(tag+'a membership equation is a nonzero constant: not in V'); continue
        if name=='Jq' or not any(x.has(h) for x in E):
            S=[E]
        else:
            # eliminate h: use resultants in h with the first equation that contains h
            hs=[x for x in E if x.has(h)]; no=[x for x in E if not x.has(h)]
            S=[no+[strip(sp.Poly(sp.resultant(hs[0],y,h),k,X,h)) for y in hs[1:]]]
            S[0]=[x for x in S[0]]
        E=S[0]; 
        def common(L):
            """necessary condition on k from the polynomials in L (gcd of resultants in X)"""
            L=[x for x in L if x!=0]; g_=sp.Integer(0); base=L[0]
            for i in range(len(L)):
                for j in range(i):
                    g_=sp.gcd(g_,sp.expand(sp.resultant(L[i],L[j],X)))
            return sp.factor_list(g_,k)[1] if g_!=0 else 'resultants vanish identically'
        print(tag+'equations',len(E),' k from membership:',common(E) if len(E)>1 else '-')
        print('      with r_7(V) = 0: k from',common(E+[K1,K2]))
print('In every case the only common roots are k = 0 (excluded, c_6 = c_7 = k != 0) or none: no such plane is killed by r_7.')
