"""Second check (supervisor): with functionals 1,c,c^2 on 1,t,t^2 and free ones on t^3,t^4, five stages cannot reach order 5.
Route: normal form A=J, 1=1, b=ell on K[t]/(t^5); C lower triangular, C1=A1; impose every caterpillar word except C^4."""
import sympy as sp
from itertools import product
R=sp.Rational
A=sp.zeros(5); 
for i in range(1,5): A[i,i-1]=R(1,i)
b=sp.Matrix([[R(1,i+1) for i in range(5)]]); one=sp.Matrix([1,0,0,0,0])
d=sp.symbols('c2:6'); C=sp.zeros(5); off=[]
for i in range(1,5): C[i,i]=d[i-1]
C[1,0]=1                                   # C1=A1=t, C_11=0
for j in range(1,5):
    for i in range(j+1,5): x=sp.Symbol(f'x{i}{j}'); C[i,j]=x; off.append(x)
def ex(w):
    co,n=R(1),0
    for ch in reversed(w):
        n+=1
        if ch=='A': co/=n
    return co/(n+1)
def eqs(skip):
    out=[]
    for n in range(5):
        for w in product('AC',repeat=n):
            # words ending in A and in C coincide on 1; the word CCCC (= CCCA) needs the functional on t^3
            if skip and n==4 and w[:3]==('C','C','C'): continue
            v=one
            for ch in reversed(w): v=(A if ch=='A' else C)*v
            e=sp.expand((b*v)[0]-ex(w))
            if e!=0: out.append(e)
    return out
E=eqs(False); lin=[e for e in E if sp.Poly(e,*off,*d).total_degree()==1]
for skip in (False,True):
    E=eqs(skip); lin=[e for e in E if sp.Poly(e,*off,*d).total_degree()==1]
    s=sp.solve(lin,off,dict=True)[0]; assert len(s)==len(off)
    rest=[sp.expand(e.subs(s)) for e in E]; rest=[e for e in rest if e!=0]
    G=sp.groebner(rest,*d,order='grevlex'); print('C^4 dropped' if skip else 'all words', [sp.factor(g) for g in G.exprs])
C0=C.subs(s); print('normal form C:'); sp.pprint(C0)
# c2=0 -> Jordan block at 0 in the leading 2x2 block. c2!=0 branches:
sub={d[2]:1}
print('remaining with c4=1:',[sp.factor(g.subs(sub)) for g in G.exprs])
Cc=C0.subs({d[2]:1,d[1]:0}); print('leading 3x3 with c3=0:',Cc[:3,:3], '-> semisimple at 0 iff c2 = 2/5')
Cd=Cc.subs(d[0],R(2,5)); c5=d[3]; print('C(0,2/5,0,1,c5)='); sp.pprint(Cd)
print('rank C =',Cd.rank(),' remaining eqs:',[sp.factor(g.subs({d[0]:R(2,5),d[1]:0,d[2]:1})) for g in G.exprs])
# coordinates of 1 in an eigenbasis: left eigenvectors applied to 1. A genuine stage needs a nonzero coordinate.
for lam in (R(2,5),R(1),c5):
    N=(Cd.T-lam*sp.eye(5)).nullspace(); print('left eigenvectors for',lam,':',[sp.simplify(n.T) for n in N],' on 1:',[sp.factor((n.T*one)[0]) for n in N])
