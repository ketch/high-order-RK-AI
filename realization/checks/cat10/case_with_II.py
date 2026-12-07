"""Own treatment of the cases of G1 x X1 that involve alternative (II) or (II'), by elimination (no om,g unknowns).
(II): <om Phi>=<om t Phi>=0, and <om J Phi>=0; <om J Psi>=0 follows since J Psi = ((t-a)Phi - J Phi)/2.  Three rows depending on c only,
so om = s kII(s), kII = vector of 3x3 minors, unless these vanish (checked: ideal of the minors in Q[c], c inverted)."""
import sys
from case_II_own import *
from sympy import gcd, resultant, gcd_list, factor_list, groebner
rII=Matrix([[expand(2520*ip(f*s**(i+1))) for i in range(4)] for f in (phi(t,c),t*phi(t,c),J(phi(t,c)))])
kII=[expand((-1)**i*rII[:, [j for j in range(4) if j!=i]].det(method='berkowitz')) for i in range(4)]
h=gcd_list(kII); print('gcd of (II)-minors:',factor_list(h)); kII=[expand(cancel_) for cancel_ in [div(x,h,c)[0] for x in kII]]
print('minors/gcd ideal:',groebner(kII,c).exprs); print('kII',[factor(x) for x in kII])
print('original minors ideal:',[factor_list(h)])
kIId=expand(sum(kII[i]*d**i for i in range(4)))          # kII(c; s=d)
omI=s*sum(kap[i]*s**i for i in range(4)); omII=s*sum(kII[i]*s**i for i in range(4))
# reflections: g = t gam(t), (a,c)->(e,d)
swp=lambda f: f.subs({a:e,c:d,d:c,e:a},simultaneous=True)
gII=expand(t*sum(swp(kII[i])*t**i for i in range(4)))
if __name__=='__main__' and len(sys.argv)>1:
    out,ch=sys.argv[1],sys.argv[2]; os.makedirs(out,exist_ok=True)
    def w(nm,vs,eqs):
        eqs=[clear(f) for f in eqs]
        with open(f'{out}/{nm}.sing','w') as H:
            H.write(f'ring r={ch},({vs}),dp;\noption(redSB);\nideal I=\n'+',\n'.join(str(f).replace('**','^') for f in eqs)+f';\nif (size(I)<>{len(eqs)}) {{ ERROR("generators lost"); }}\nideal H=std(I);\nif (reduce(poly(1),H)==0) {{ print("{nm} UNIT"); }} else {{ print("{nm} NOTUNIT dim "+string(dim(H))+" mult "+string(mult(H))); }}\nquit;\n')
    # (II)x(II'): kII_c(d)=0, kII_d(c)=0, <om g>=0, <t om g>=0   (four equations in c,d)
    w('II_II','c,d,z',[kIId,swp(kIId),ip(omII*gII),ip(t*omII*gII),z*c*d-1])
    # (I)x(II'): F(a,c)=0, kap(d)=0, gII_d(c)=0, <om g>, <t om g>; generic (a,c): not both roots of Q
    w('I_II_generic','a,c,d,z',[F,kd,swp(kIId),ip(omI*gII),ip(t*omI*gII),z*c*d*Q(c)-1])
    # g in G1(c,a), g from (II'): gII_d(c)=0 and the relation linear in a; Q(c)=0 and F(a,c)=0
    q2=kII[3]; q1=expand(kII[2]+d*q2); q0=expand(kII[1]+d*q1); lin=expand(e*(2*q0+d*q1+d**2*q2)-d*q0)     # om_II in X1(d,e)
    w('I_II_Qc0','a,c,d,z',[Q(c),F,swp(kIId),swp(lin),z*c*d-1])
