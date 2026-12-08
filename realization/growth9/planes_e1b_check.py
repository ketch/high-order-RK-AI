"""Control of planes_e1b.py by another method. For each case: solve the membership conditions (f in V) by a lex Groebner basis (finite set),
then evaluate the residuals of N_7(v1), N_7(v2) at all complex solutions numerically (50 digits). N_7(f) must be 0 there (f itself is killed by N_7
only if f is in <q,tq,Jq>: built-in positive control); the other vector of V must have a nonzero value."""
import sympy as sp, mpmath as mp
mp.mp.dps=50
t,x,k,d,h=sp.symbols('t x k d h')
J=lambda f: sum(c*t**(m[0]+1)/(m[0]+1) for m,c in sp.Poly(sp.expand(f),t).terms())
qI=sp.expand(t**2*(t-1)**2); qII=sp.expand(t*(t-1)*(2*t-1)*(t-k)); A=k**3*(6*k**2-15*k+10)
n=0
for a in range(2,6):
    N=6; z={N:sp.Integer(1)}
    for j in range(N-1,a,-1): z[j]=sp.cancel(x*(j+1)*(j-a)*z[j+1]/(j*(j-a)-N*(N-a)))
    z2=sum(c*t**j for j,c in z.items()); z1=sp.expand(-(t-x)*sp.diff(z2,t)); v1,v2=sp.diff(z1,t),sp.diff(z2,t)
    co=lambda f:[sp.Poly(f,t).coeff_monomial(t**i) for i in range(1,6)]
    for op,q in (('I',qI),('II',qII)):
        for nm,f in (('Jq',J(q)),('(t-h)q',sp.expand((t-h)*q))):
            M=sp.Matrix([co(v1),co(v2),co(f)]); import itertools
            mins=[sp.expand(M[:,list(c)].det()) for c in itertools.combinations(range(5),3)]; mins=[m for m in mins if m!=0]
            un=[u for u in (h,x,k) if any(m.has(u) for m in mins)]
            Y=sp.Symbol('Y'); sat=x*(k*(k-1) if op=='II' else 1)
            G=sp.groebner(mins+[sat*Y-1],Y,*un,order='lex')
            if G.exprs==[1]: print(a,op,nm,'not in V for any x'); continue
            sols=sp.solve_poly_system([g for g in G.exprs if not g.has(Y)],*un) if False else None
            last=un[-1]; uni=[g for g in G.exprs if g.free_symbols=={last}]
            if not uni: print(a,op,nm,'not finite',G.exprs); continue
            for r in sp.Poly(uni[-1],last).nroots(n=50,maxsteps=500):
                S=[{last:r}]
                for u in reversed(un[:-1]):
                    T=[]
                    for s in S:
                        ps=[sp.Poly(g.subs(s),u) for g in G.exprs if not g.has(Y) and g.has(u) and g.free_symbols<=set(s)|{u}]
                        p=min(ps,key=lambda p:p.degree()); T+=[{**s,u:w} for w in p.nroots(n=50,maxsteps=500)]
                    S=T
                for s in S:
                    w1,w2,ff=[sp.expand(v.subs(s)) for v in (v1,v2,f)]
                    if op=='II': val=lambda g:(g.subs(t,s[k])-A.subs(s)*g.subs(t,1)); r3=[abs(sp.N(val(g),30)) for g in (w1,w2,ff)]; txt='|N7| on v1,v2,f: '
                    else: D=lambda g,c:sp.diff(g,t).subs(t,c); r3=[abs(sp.N(D(w1,1)*D(w2,0)-D(w2,1)*D(w1,0),30)),abs(sp.N(D(w1,1),30)),abs(sp.N(D(w1,0),30))]; txt='det for d, v1\'(1), v1\'(0): '
                    n+=1; print(a,op,nm,{str(u):str(sp.N(v,8)) for u,v in s.items()},txt,[str(sp.N(y,5)) for y in r3],flush=True)
print(n,'points')
