"""Opening of the type of Zhang's order 11 method, continued with dim F_6 = 7 and G = <t, Ct> (NOTES.md, Section 7). Exact, sympy.
Scaled so that c = c4 = c5 = 1; a = c7 = c6, b = c8, d = c9 (as multiples of c).  Prints t7, t8 and the two conditions on stage 9."""
import sympy as sp, pickle, os
a,b,d=sp.symbols('a b d')
R=sp.Rational
ev=lambda r:sp.Matrix([r**k for k in range(1,6)]); evJ=lambda r:sp.Matrix([r**(k+1)/sp.Integer(k+1) for k in range(1,6)])
one=sp.Matrix([1]*5); phi=sp.Matrix([(1-a)/a,1,2,3,0]); e5=sp.Matrix([0,0,0,0,1])
t7=sp.factor(10*a**3-15*a**4+6*a**5); z7=ev(a)-t7*one
# Psi_a = Psi0 + a Psi1 = evJ(a)/t7
Pa=evJ(a)/t7
X,Y,U,V,W=sp.symbols('X Y U V W')    # (b-a) t8 Psi1 = X*one4 + Y*phi + W e5,  t8=V, a87=U
one4=sp.Matrix([1,1,1,1,0])
eq=evJ(b)-V*Pa-X*one4-Y*phi-W*e5-U*z7
s=sp.solve(list(eq),[X,Y,U,V,W],dict=True)[0]
t8=sp.factor(s[V]); a87=sp.factor(s[U]); print("t8 =",t8); print("a87 =",a87)
z8=ev(b)-t8*one
P1=(s[X]*one4+s[Y]*phi+s[W]*e5)/((b-a)*t8); P1=P1.applyfunc(sp.factor)
M=sp.Matrix.hstack(z7,z8,(Pa+(d-a)*P1),evJ(d)).applyfunc(sp.together)
def mi(rows): return sp.factor(sp.together(M.extract(rows,[0,1,2,3]).det(method='berkowitz')))
c1=mi([0,1,2,3]); c2=mi([1,2,3,4]); c3=mi([0,1,2,4])
n=[sp.factor(sp.numer(q)) for q in (c1,c2,c3)]
for q in n:
    print("factors:",[(sp.Poly(f,a,b,d).total_degree(),m, f if len(str(f))<200 else '...') for f,m in sp.factor_list(q)[1]])
pickle.dump((t7,t8,n),open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"tmp","opening.pkl"),"wb"))
