"""Left II-beta F2, the component F(c)=0. Norm over the ordered roots."""
import os,subprocess
import sympy as S
from endpoint_opening import b,t,eligible
from endpoint_pair import shape

def candidates():
    v=shape(1,5,b); f=sum(a*t**i for i,a in enumerate(v))
    U,V,W=S.symbols('U V W')
    scale=S.ilcm(*(S.Poly(a,b).clear_denoms()[0] for a in v))
    H=sum(v[i]*scale**(i-1)*U**(5-i) for i in range(1,6))
    H3=S.cancel((H.subs(U,V)-H)/(V-U))
    H2=S.cancel((H3.subs(V,W)-H3)/(W-V))
    c,y,x=(scale/q for q in (U,V,W))
    a=(y/c)**3*(6*(y/c)**2-15*y/c+10)
    j=S.integrate(f,t)
    Jf=lambda q:j.subs(t,q)
    P=lambda q:q**6/30-(3*c/2+y)*q**5/20+(c*c+3*c*y)*q**4/24-c*c*y*q**3/12
    g=(c-x)*(Jf(x)*P(y)-Jf(y)*P(x))-a*(y-x)*(Jf(x)*P(c)-Jf(c)*P(x))
    E=S.Poly(S.fraction(S.cancel(g))[0],W,V,U,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
    # Distinct roots justify deleting factors U-V, V-W and U-W.
    for d in (U-V,V-W,U-W):
        while S.rem(E,d,*d.free_symbols)==0:E=S.cancel(E/d)
    data='\n'.join(str(S.expand(q)).replace('**','^') for q in (H2,H3,H,E))+'\n'
    out=subprocess.run([os.environ['SPLIT_EXE']],input=data,text=True,capture_output=True,check=True,timeout=80)
    R=S.sympify(out.stdout.strip().replace('^','**'),locals={'b':b})
    roots=eligible(R,1)
    print('[X] II-beta F2 with opening node a root, ordered-root norm degrees',[S.degree(q,b) for q in roots],flush=True)
    return roots
if __name__=='__main__':candidates()
