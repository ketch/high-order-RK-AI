"""aa_ctl.py: control of aa.py against aa61.py (planes.cpp conventions) modulo 61: Ib F4 ends at x = c_8 = 47 (d = 39),
two different scales and nodes.  The twelve numbers of aa.py must be proportional to those of aa61.py."""
import sympy as sp, aa, aa61
q=61; inv=lambda a: pow(a%q,q-2,q)
V,E,sat=aa.system('IbF4','IbF4')
P1,g1,x1,P2,g2,x2,z=V
pt={P1:47,g1:inv(58),x1:35,P2:47,g2:inv(6),x2:27}
mine=[int(sp.Rational(sp.expand(e.subs(pt))).p*pow(int(sp.Rational(sp.expand(e.subs(pt))).q),q-2,q))%q for e in E]
Lw=[W for nm,o,W in aa61.ends('Ib',47,39,58,35) if nm=='F4'][0]; Rw=[W for nm,o,W in aa61.ends('Ib',47,39,6,27) if nm=='F4'][0]
ref=[aa61.B(wp,h) for wp in Rw for w in Lw for h in (w,aa61.J(w),aa61.X(w))]
print('aa.py :',mine); print('aa61  :',ref)
i=next(i for i,r in enumerate(ref) if r); f=mine[i]*inv(ref[i])%q
print('proportional:',all((m-f*r)%q==0 for m,r in zip(mine,ref)),'factor',f)
