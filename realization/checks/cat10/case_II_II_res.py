"""(II)x(II') over Z by resultants: k(c,d)=kII_c(d), k(d,c), B0=<om g>, B1=<t om g> are polynomials in c,d only (om, g = minor vectors, never zero for c,d != 0)."""
from case_with_II import *
import flint
ctx=flint.fmpz_mpoly_ctx.get(('c','d'),flint.Ordering.lex)
def conv(f): P=Poly(clear(f),c,d); return ctx.from_dict({tuple(m):int(x) for m,x in P.terms()})
k1=conv(kIId); k2=conv(swp(kIId)); B0=conv(ip(omII*gII)); B1=conv(ip(t*omII*gII))
fac=lambda P:[(f.degrees(),m,str(f) if len(f.to_dict())<8 else '...') for f,m in P.factor()[1]]
print('k',fac(k1),'B0',fac(B0),'B1',fac(B1))
sym=[nm for nm,x in (('k^',k2),('B0',B0),('B1',B1)) if k1.resultant(x,'d')==0]; print('proportional to k(c,d) (k irreducible):',sym)
R=[(nm,k1.resultant(x,'d')) for nm,x in (('k^',k2),('B0',B0),('B1',B1))]; R=[(nm,x) for nm,x in R if x!=0]; assert R
for nm,x in R: print('Res_d(k,'+nm+')',fac(x))
g=R[0][1]
for nm,x in R[1:]: g=g.gcd(x)
print('gcd:',g)
