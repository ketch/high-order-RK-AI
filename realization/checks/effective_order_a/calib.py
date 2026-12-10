import sys, random
from effv import *
from mpmath import mpf
from fractions import Fraction
mp.dps = 50
# 1. product convention: composed tableau
random.seed(1)
def rnd_method(s):
    A = [[mpf(random.uniform(-1,1)) if j < i else mpf(0) for j in range(s)] for i in range(s)]
    b = [mpf(random.uniform(-1,1)) for _ in range(s)]
    return A, b
A1,b1 = rnd_method(3); A2,b2 = rnd_method(4)
s1,s2=3,4
A = [[mpf(0)]*(s1+s2) for _ in range(s1+s2)]
for i in range(s1):
    for j in range(s1): A[i][j]=A1[i][j]
for i in range(s2):
    for j in range(s1): A[s1+i][j]=b1[j]
    for j in range(s2): A[s1+i][s1+j]=A2[i][j]
b = b1+b2
trs = all_trees(7)
a1=weights(A1,b1,trs); a2=weights(A2,b2,trs); a12=weights(A,b,trs)
err = max(abs(star(a1,a2,t)-a12[t]) for t in trs)
print("product convention vs composed tableau, max err (orders<=7):", mp.nstr(err,3))
e = {t: mpf(1)/gamma(t) for t in trs}
print("e*e = 2^|t| e :", mp.nstr(max(abs(star(e,e,t)-mpf(2)**order(t)*e[t]) for t in trs),3))
print("tree counts", [len(trees_of(n)) for n in range(1,10)], "caterpillars", [sum(is_cat(t) for t in trees_of(n)) for n in range(1,13)])
# 2. L matrix by finite differences check (small orders) : affine in beta(n-1) - done implicitly; check associativity
a3=weights(*rnd_method(3),trs)
print("assoc:", mp.nstr(max(abs(star(star(a1,a2,t) and {u:star(a1,a2,u) for u in trs},a3,t)-star(a1,{u:star(a2,a3,u) for u in trs},t)) for t in trs),3))
# 3. calibration methods
def rep(name, A, b, p, restrict=None):
    al, d1, res = effective_order(A, b, p, restrict)
    print(name, "sum b-1:", mp.nstr(d1,3), "resid by order:", {n: mp.nstr(v,3) for n,v in res.items()})
F=Fraction
def M(rows, bs):
    s=len(bs); A=[[mpf(0)]*s for _ in range(s)]
    for (i,j),v in rows.items(): A[i][j]=mpf(v.numerator)/v.denominator
    return A,[mpf(v.numerator)/v.denominator for v in bs]
# Butcher 1969 effective order 5
A5,b5 = M({(1,0):F(1,5),(2,1):F(2,5),(3,0):F(3,16),(3,2):F(5,16),(4,0):F(1,4),(4,2):F(-5,4),(4,3):F(2)},[F(1,6),0,0,F(2,3),F(1,6)])
b5=[mpf(1)/6,mpf(0),mpf(0),mpf(2)/3,mpf(1)/6]
rep("Butcher69 eff5 (test to 6)", A5, b5, 6)
# beta values order 4
al = weights(A5,b5,all_trees(6)); beta,_ = solve_beta(al,5)
print("beta order 2,3:", {t:mp.nstr(v,6) for t,v in beta.items() if order(t) in (2,3)})
print("beta order 4:", {t:mp.nstr(v,8) for t,v in beta.items() if order(t)==4}, " 1/960=",1/960., 1/480.)
# RK4
A4=[[0]*4 for _ in range(4)]; A4=[[mpf(0)]*4 for _ in range(4)]
A4[1][0]=mpf(1)/2;A4[2][1]=mpf(1)/2;A4[3][2]=mpf(1)
b4=[mpf(1)/6,mpf(1)/3,mpf(1)/3,mpf(1)/6]
rep("RK4 (test to 5)", A4,b4,5)
# Butcher order 6, 7 stages
R=lambda a,b_: mpf(a)/b_
rows={(1,0):F(1,3),(2,1):F(2,3),(3,0):F(1,12),(3,1):F(1,3),(3,2):F(-1,12),(4,0):F(-1,16),(4,1):F(9,8),(4,2):F(-3,16),(4,3):F(-3,8),
 (5,1):F(9,8),(5,2):F(-3,8),(5,3):F(-3,4),(5,4):F(1,2),(6,0):F(9,44),(6,1):F(-9,11),(6,2):F(63,44),(6,3):F(18,11),(6,5):F(-16,11)}
A6,_=M(rows,[0]*7); b6=[mpf(11)/120,mpf(0),mpf(27)/40,mpf(27)/40,mpf(-4)/15,mpf(-4)/15,mpf(11)/120]
al=weights(A6,b6,all_trees(7))
print("classical order 6 check: max |alpha-e|, |t|<=6:", mp.nstr(max(abs(al[t]-mpf(1)/gamma(t)) for t in all_trees(6)),3), " order 7 fails:", mp.nstr(max(abs(al[t]-mpf(1)/gamma(t)) for t in trees_of(7)),3))
rep("Butcher order-6 7-stage (test to 7)", A6,b6,7)
