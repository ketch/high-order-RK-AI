"""Exact squarefree structure of the special fibres of C: C(k*, X) for k* = 2, 1, 0; the k^420 row (k = infinity);
N(X) = C(k1, X) C(k2, X) for the two roots k1, k2 of q = 6k^2 - 15k + 10.  Multiplicity at X = infinity = 324 - degree."""
import flint, sys, time
vals=[int(x) for x in open(sys.argv[1]).read().split()]
C=[vals[421*i:421*(i+1)] for i in range(325)]
def at(k):
    return flint.fmpq_poly([sum((flint.fmpq(c)*k**j for j,c in enumerate(row) if c), flint.fmpq(0)) for row in C])
def report(name, f):
    f=f.numer() if hasattr(f,"numer") else f
    c, fac = f.factor_squarefree()
    print(name, "degree", f.degree(), "mult at infinity", 324-f.degree(), "squarefree parts (mult: degree):",
          sorted([(m, g.degree()) for g, m in fac]), flush=True)
    for g, m in fac:
        if m>1 and g.degree()<=4: print("   mult", m, "factor", g)
for k in [2,1,0]:
    report("k=%d"%k, at(flint.fmpq(k)))
report("k=inf", flint.fmpz_poly([row[420] for row in C]))
# q: f = A + k B modulo q
A=[];B=[]
qpoly=flint.fmpq_poly([10,-15,6])
for row in C:
    r=flint.fmpq_poly(row) % qpoly
    cs=r.coeffs()+[flint.fmpq(0)]*2
    A.append(cs[0]); B.append(cs[1])
A=flint.fmpq_poly(A); B=flint.fmpq_poly(B)
N=A*A+flint.fmpq(15,6)*A*B+flint.fmpq(10,6)*B*B
report("q: N = f(k1) f(k2)", N)
