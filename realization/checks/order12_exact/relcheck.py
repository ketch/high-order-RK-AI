# supervisor check of cgpt/order12-exact-2/relations.txt (own code; parse with sympy only)
import sys, sympy as sp, mpmath as mp
sys.set_int_max_str_digits(0)
d,z,h=sp.symbols('d z h')
rel={}
for L in open(sys.argv[1]):
    t=L.split(None,2)
    if t and t[0]=='var': rel[t[1]]=sp.sympify(t[2].replace('^','**'),locals={'d':d,'z':z,'h':h})
Pd=sp.Poly(rel['d'],d); Qz=sp.Poly(rel['z'],z); Hh=sp.Poly(rel['h'],h)
print('degrees', Pd.degree(), Qz.degree(), Hh.degree(), 'monic', Pd.LC(), Qz.LC(), Hh.LC())
print('h-relation free of z:', z not in rel['h'].free_symbols)
# 1. numerically at the circuit's real point (evalc.py values, 140 digits)
mp.mp.dps=140
vals={}
for L in open(sys.argv[2]):
    k,v=L.split(); vals[k]=mp.mpf(v)
f=lambda e: sp.lambdify((d,z,h),e,'mpmath')(vals['d'],vals['z'],vals['h'])
for k in 'dzh': print('relation',k,'at the real point:',mp.nstr(abs(f(rel[k])),3))
# 2. modulo p at given points
def modp(e,p,pt):
    v=sp.Rational(e.subs({d:pt[0],z:pt[1],h:pt[2]}))
    return int(v.p)%p*pow(int(v.q)%p,-1,p)%p
for p,pt in [(100019,(36906,85902,94510)),(100019,(23224,3089,44130)),(100043,(588,7290,10990))]:
    print('mod',p,pt,[modp(rel[k],p,pt) for k in 'dzh'])
# 3. irreducibility of the octic at a place p=1009 (own root finding)
p=1009
for dd in range(p):
    if modp(rel['d'],p,(dd,0,0))==0 and Pd.diff(d).subs(d,dd)!=0:
        for zz in range(p):
            if modp(rel['z'],p,(dd,zz,0))==0:
                co=[modp(c,p,(dd,zz,0)) for c in Hh.all_coeffs()]
                fac=sp.factor_list(sp.Poly(co,h,modulus=p))
                print('p 1009 d',dd,'z',zz,'octic',co[::-1],'factor degrees',[sp.Poly(f_,h).degree() for f_,_ in fac[1]])
# 4. field degree 192: P irreducible over Q; simple roots at the places used; quadratic irreducible at p = 101
print('P irreducible over Q:', len(sp.factor_list(Pd.as_expr()*2415265875)[1])==1 and sp.factor_list(Pd.as_expr()*2415265875)[1][0][1]==1, sp.Poly(Pd.as_expr()*2415265875, d).is_irreducible)
for p,dd in [(101,12),(1009,852)]:
    print('p',p,'d',dd,'P(d) mod p',modp(rel['d'],p,(dd,0,0)),"P'(d) mod p",modp(sp.diff(rel['d'],d),p,(dd,0,0)))
co=[modp(c,101,(12,0,0)) for c in Qz.all_coeffs()]
print('p 101 d 12: quadratic',co,'irreducible mod 101:',sp.Poly(co,z,modulus=101).is_irreducible)
for zz in (619,636):
    print('p 1009 z',zz,"Q'(z) mod p",modp(sp.diff(rel['z'],z),1009,(852,zz,0)))
