"""Control for Steps 4-5 of PROOF.md (q=4, m=0): keep c_4 = c_5 but drop 'th = 0' (the only use of diagonal C in Step 4), and the same for the reflection.
om has moments (k+1-h) M_{k+1} = (k+1) c M_k; g(1-t) is the same polynomial with (d,f) instead of (c,h), d = 1-c_6 = 1-c_7.
Writes relaxed_step4.sing (over Q): existence of om, g and <om g> = <t om g> = <om Jg> = 0, with c d != 0.
usage: python3 relaxed_step4.py; Singular -q relaxed_step4.sing"""
from sympy import *
t,c,h,d,f=symbols('t c h d f'); I=lambda p:integrate(expand(p),(t,0,1))
def omega(c,h):
    M=[(2-h)*(3-h)*(4-h),2*c*(3-h)*(4-h),6*c**2*(4-h),24*c**3]
    assert all(expand((k+1-h)*M[k]-(k+1)*c*M[k-1])==0 for k in (1,2,3))
    k=Matrix(3,3,lambda i,j:I(t**(i+1+j)*(1-t))).inv()*Matrix(M[:3]); om=expand(sum(k[j]*t**j for j in range(3))*(1-t))
    assert all(expand(I(om*t**(j+1))-M[j])==0 for j in range(3)); return om,expand(I(om*t**4)-M[3])
om,F=omega(c,h); gs,F2=omega(d,f); g=expand(gs.subs(t,1-t)); Jg=integrate(g,(t,0,t))
E=[Poly(e,h,f,c,d).clear_denoms()[1].primitive()[1].as_expr() for e in (F,F2,expand(I(om*g)),expand(I(t*om*g)),expand(I(om*Jg)))]
open('relaxed_step4.sing','w').write('LIB "primdec.lib";\nring R=0,(z,h,f,c,d),dp;\nideal I='+',\n'.join(str(expand(e)).replace('**','^') for e in E)+
 ',z*c*d-1;\nideal G=std(I); "dimension:",dim(G);\nlist L=minAssGTZ(I); "components over Q:",size(L);\nideal H=I,h; ideal H2=I,h,f; "unit ideal with th=0 on one side, on both sides (1 = yes):",reduce(1,std(H))==0,reduce(1,std(H2))==0;\nquit;\n')
