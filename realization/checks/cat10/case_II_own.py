"""Own treatment of G1 x X1, alternatives (I) and (I').  No Groebner basis with om, g as unknowns.
Facts proved in CHECK_CAT10.md:
 (i)  (I) = 3 linear conditions on kap (om = s kap(s), deg kap<=3); rank 3 unless a != c are both roots of Q.
 (ii) <om J Phi> = 0 adds one row: determinant F(a,c) = 0.   <om J Psi> = 0 follows from (I) and (ii).
 (iii) om in X1(d,e)  <=>  kap(d)=0 and, with kap=(s-d)(r0+r1 s+r2 s^2):  e(2 r0+d r1+d^2 r2) = d r0      (d != 0).
 By t <-> 1-t, (a,c,d,e) <-> (e,d,c,a) the same holds for g = t gam(t).
writes Singular files:  gen_* : ideal in a,c,d,e for the generic case;  sp1_*: (a,c) special, (e,d) not;  sp2: both special
"""
import sys
from cut_ideals import *
from sympy import factor, div, gcd_list, Poly, factor_list
k=symbols('k0:4')
v=symbols('v')
om=s*sum(k[i]*s**i for i in range(4))
def rowsI(A_,C_): return Matrix([[expand(2520*ip((t-A_)*(t-C_)*t**j*s**(i+1))) for i in range(4)] for j in (1,2,3)])
MI=rowsI(a,c)
kap=[expand((-1)**i*MI[:, [j for j in range(4) if j!=i]].det(method='berkowitz')) for i in range(4)]
g0=gcd_list(kap); print('common factor of minors',g0)
kap=[expand(x/g0) for x in kap]
rJ=[expand(2520*ip(J(phi(t,c))*s**(i+1))) for i in range(4)]
F=sum(x*y_ for x,y_ in zip(rJ,kap)); fl=factor_list(expand(F)); print('F factors',fl); 
F=expand(F)
# dependence (ii): J Psi orthogonality is in the span of the others

assert all(expand(ip(J(psi(t,c,a))*s**(i+1)) - ip(((t-a)*phi(t,c)/2 - J(phi(t,c))/2)*s**(i+1)))==0 for i in range(4))
kd=expand(sum(kap[i]*d**i for i in range(4)))
# synthetic division by (s-d): kap = (s-d)(r0+r1 s+r2 s^2)+rem
r2=kap[3]; r1=expand(kap[2]+d*r2); r0=expand(kap[1]+d*r1); assert expand(kap[0]+d*r0-kd)==0
le=expand(e*(2*r0+d*r1+d**2*r2)-d*r0)
# check (iii) as an identity: the functional kills s(s-d),(2s-d)(s-e)
for q in (v*(v-d),(2*v-d)*(v-e)):
    P=Poly(expand(q),v); q0,q1,q2=[P.coeff_monomial(v**i) for i in range(3)]; assert expand(e*(2*q0+d*q1+d**2*q2)-d*q0)==0
sw={a:e,c:d,d:c,e:a}
refl=lambda f: expand(f.subs(sw,simultaneous=True))
Q=lambda x: 42*x**4-84*x**3+56*x**2-14*x+1
if __name__=='__main__':
    out,ch=sys.argv[1],sys.argv[2]; os.makedirs(out,exist_ok=True)
    def w(nm,vs,eqs,order='dp'):
        eqs=[clear(f) for f in eqs]
        with open(f'{out}/{nm}.sing','w') as H:
            H.write(f'ring r={ch},({vs}),{order};\noption(redSB);\nideal I=\n'+',\n'.join(str(f).replace('**','^') for f in eqs)+f';\nif (size(I)<>{len(eqs)}) {{ ERROR("generators lost"); }}\nideal H=std(I);\nif (reduce(poly(1),H)==0) {{ print("{nm} UNIT"); }} else {{ print("{nm} NOTUNIT dim "+string(dim(H))+" mult "+string(mult(H))); }}\nquit;\n')
    base=[F,kd,le]; rb=[refl(f) for f in base]
    w('gen_all','a,c,d,e,z',base+rb+[z*c*d-1])
    w('gen_noinv','a,c,d,e',base+rb)
    w('gen_half','a,c,d',[F,kd])
    sp=[Q(c),expand(div(Q(c)-Q(a),c-a,c,a)[0])]; rsp=[refl(f) for f in sp]
    # (a,c) special: om lies in a 2-dim space; g is still given by minors in (e,d): conditions on g only
    w('sp1_g','a,c,d,e,z',sp+rb+[z*d-1])
    # both special: use only om in X1(d,e), om=x0 Phi'+x1 Psi', with (I) and <om J Phi>
    xs,ys,eo,eg,eb=system(1,1,'I','I')
    w('sp2_0','a,c,d,e,x1',sp+rsp+[f.subs({x0:1}) for f in eo]); w('sp2_1','a,c,d,e',sp+rsp+[f.subs({x0:0,x1:1}) for f in eo])
