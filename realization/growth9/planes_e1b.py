"""planes_e1b.py: exact over Q. Is J q (states alpha, gamma) or (t-h) q (state beta) in a plane V = <z1',z2'>, t z1' = a z1 - N(N-a) z2, (t-x) z2' = -z1, N = 6, x != 0?
q = t^2(t-1)^2 (opening I) or t(t-1)(2t-1)(t-k) (opening II). Then N_7 on V. Groebner bases over Q."""
import sympy as sp
t,x,k,d,h,s1,s2,Y,Z=sp.symbols('t x k d h s1 s2 Y Z')
J=lambda f: sum(c*t**(m[0]+1)/(m[0]+1) for m,c in sp.Poly(sp.expand(f),t).terms())
qI=sp.expand(t**2*(t-1)**2); qII=sp.expand(t*(t-1)*(2*t-1)*(t-k)); A=k**3*(6*k**2-15*k+10)
for a in range(2,6):
    N=6; z={N:sp.Integer(1)}
    for j in range(N-1,a,-1): z[j]=sp.cancel(x*(j+1)*(j-a)*z[j+1]/(j*(j-a)-N*(N-a)))
    z2=sum(c*t**j for j,c in z.items()); z1=sp.expand(-(t-x)*sp.diff(z2,t)); v1,v2=sp.diff(z1,t),sp.diff(z2,t)
    for op,q in (('I',qI),('II',qII)):
        for nm,f in (('Jq',J(q)),('(t-h)q',sp.expand((t-h)*q))):
            E=[c for c in sp.Poly(sp.expand(f-s1*v1-s2*v2),t).coeffs()]+[x*Y-1]+([k*(k-1)*Z-1] if op=='II' else [])
            gens=[s1,s2,Y]+([Z] if op=='II' else [])+([h] if 'h' in nm else [])+[x]+([k] if op=='II' else [])
            # N_7 kills V
            if op=='II': E+=[sp.expand(v.subs(t,k)-A*v.subs(t,1)) for v in (v1,v2)]
            else: E+=[sp.expand(sp.diff(v,t).subs(t,1)+d*sp.diff(v,t).subs(t,0)) for v in (v1,v2)]; gens=[d]+gens
            G=sp.groebner(E,*gens,order='grevlex')
            out=[str(sp.factor(g)) for g in G.exprs]
            print('a',a,op,nm,'in V and N_7(V) = 0:', 'impossible' if G.exprs==[1] else out,flush=True)
