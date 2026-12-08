"""Type A openings (11 stages, U(5) = <v0>) other than I alpha F4: for which v0 do stages of orders 7, 8, 8, 8 exist?
Condition Delta(v0) = 0: the six polynomials s^2 a - 0, ... (a = s v0 - 2 om): s^2 a, s a, a, u, s u, J u are dependent (degrees 3..8); then g = s^2 - P s + M has the zeros p, w.   [X]
Curves of v0: one_more/order14_proof3/NOTES.md, Section 4 (unit c = 1)."""
import sympy as sp, sys
s,e,x,k,g=sp.symbols('s e x k g'); Q=sp.Rational
J=lambda f: sp.integrate(sp.expand(f),(s,0,s))
p3=sp.expand(s*(s-1)*(s-Q(1,2)))
def vecs(v0):
    om=J(v0); u=J(om); a=s*v0-2*om; L=[s**2*a,s*a,a,u,s*u,J(u)]; return [[sp.expand(f).coeff(s,j) for j in range(3,9)] for f in L]
def delta(v0,var):
    from sympy.polys.matrices import DomainMatrix
    M=sp.Matrix(vecs(v0)).applyfunc(sp.cancel); return sp.factor(M.det(method='berkowitz'))
def F4(h,e):  # v_1 = 1, v_j = e h_j/(j-1)
    h=sp.Poly(sp.expand(h),s); return s+sum(e*h.coeff_monomial(s**j)/(j-1)*s**j for j in range(2,6))
def report(name,v0,var,extra=()):
    D=sp.numer(sp.together(delta(v0,var))); print("==",name,sp.factor(D) if len(str(D))<900 else [ (sp.Poly(f,var).degree(),m) for f,m in sp.factor_list(D)[1]])
    for f,m in sp.factor_list(D,var)[1]:
        for z in sp.Poly(f,var).nroots(n=30,maxsteps=500):
            if abs(sp.im(z))>1e-20: continue
            z=sp.re(z); V=sp.Poly(sp.N(v0.subs(var,z),30),s) if not v0.subs(var,z).has(sp.zoo,sp.nan) else None
            if V is None: print("   ",var,z,"pole"); continue
            import mpmath as mp; mp.mp.dps=28; vv=sp.expand(v0.subs(var,z)); M=mp.matrix([[mp.mpf(str(sp.N(c,30))) for c in r] for r in vecs(vv)]).T
            U,S,W=mp.svd_r(M); n=[W[5,i] for i in range(6)]; n2=S[4]
            if abs(n[0])<1e-15 or n2<1e-12: print("   ",var,sp.N(z,14),"mult",m,"leading coefficient of g is 0 or rank < 5: ",mp.nstr(S.T,4),mp.nstr(n[:3],4)); continue
            P,Mm=-n[1]/n[0],n[2]/n[0]; dis=mp.mpc(P**2-4*Mm)
            print("   ",var,sp.N(z,14),"mult",m,"sv %.0e %.0e"%(S[5],S[4]),"P",mp.nstr(P,8),"M",mp.nstr(Mm,8),"nodes",[mp.nstr((P+t*mp.sqrt(dis))/2,8) for t in (1,-1)],"v0",[sp.N(V.coeff_monomial(s**j),7) for j in range(1,6)])
if __name__=='__main__':
    q=J(p3)*4
    report('Ia-F4 (control)',F4(J(p3),e),e)
    report('Ib-F4h',F4((s-Q(1,2))*q,e),e)
    report('Ib-F4',F4((s-x)*q,(24*x**2-24*x-12)/(8*x**3-11*x**2)),x)
    report('IIa-F4',F4(J((s-k)*p3),(72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2)),k)
