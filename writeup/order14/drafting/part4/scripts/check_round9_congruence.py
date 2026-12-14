import sympy as sp, random
th=[54,-675,3300,-7425,7722,-3003]
G=[54*th[j-1]+(j+1)*(th[j] if j<6 else 0) for j in range(1,7)]
def v0(V): return sum(th[i]*V[i] for i in range(6))
def Sig(V): full=[v0(V)]+list(V); return [j*full[j-1] for j in range(1,7)]
def Sig2(V): full=[v0(V)]+list(V); return [sum(G[i]*V[i] for i in range(6))]+[j*(j-1)*full[j-2] for j in range(2,7)]
def Jm(V): return [j*V[j-1] for j in range(1,7)]
Bv=[-j*th[j-1] for j in range(1,7)]
for trial in range(5):
    y=[sp.Rational(random.randint(-50,50),random.randint(1,9)) for _ in range(6)]; w=sp.Rational(random.randint(-50,50),random.randint(1,9))
    Sy=Sig(y); z=[w*Sy[j]-Jm(y)[j] for j in range(6)]; Sz=Sig(z)
    cons=sp.Matrix([y,z,Sy,Sz])
    P=lambda V: Jm(Sig(V))
    c1=[w*Sig2(y)[j]-P(y)[j]+(sum(Bv[i]*y[i] for i in range(6)) if j==0 else 0) for j in range(6)]
    c2=[w*P(y)[j]-Jm(Jm(y))[j] for j in range(6)]
    print(cons.rank(), cons.col_join(sp.Matrix([c1])).rank(), cons.col_join(sp.Matrix([c2])).rank())
