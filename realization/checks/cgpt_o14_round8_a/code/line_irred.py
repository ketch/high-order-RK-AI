"""C restricted to the line k = 2X + 3 (the line of the first-pivot proof): degree and irreducibility over Q."""
import flint, time, sys
vals=[int(x) for x in open(sys.argv[1]).read().split()]
C=[vals[421*i:421*(i+1)] for i in range(325)]
X=flint.fmpz_poly([0,1]); kk=flint.fmpz_poly([3,2])
nz=[(i,j) for i in range(325) for j in range(421) if C[i][j]]
import math
g=0
for i,j in nz: g=math.gcd(g,C[i][j])
print("C: max total degree", max(i+j for i,j in nz), "X-degree", max(i for i,j in nz), "k-degree", max(j for i,j in nz),
      "nonzero coefficients", len(nz), "max bits", max(abs(C[i][j]).bit_length() for i,j in nz), "content", g, flush=True)
t=time.time()
kp=[flint.fmpz_poly([1])]
for j in range(420): kp.append(kp[-1]*kk)
f=flint.fmpz_poly([0]); Xp=flint.fmpz_poly([1])
for i in range(325):
    row=sum((kp[j]*C[i][j] for j in range(421) if C[i][j]), flint.fmpz_poly([0]))
    f+=row*Xp; Xp*=X
print("degree on the line", f.degree(), "content bits", f.content().bit_length() if hasattr(f.content(),"bit_length") else f.content(), "%.1fs"%(time.time()-t), flush=True)
g=f.gcd(f.derivative()); print("squarefree:", g.degree()==0, flush=True)
fac=f.factor()
print("factorization: content", fac[0], "factors (degree, multiplicity):", [(p.degree(),m) for p,m in fac[1]], "%.1fs"%(time.time()-t))
