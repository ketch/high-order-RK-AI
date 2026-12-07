"""Own implementation of the cut 7|8 systems, written from Sections 4-5 of NOTES.md (statements only), before reading the author's code.
om in X (polynomials in s=1-t divisible by s, degree<=4), g in G (divisible by t, degree<=4).
Conditions used:  <om J h>=0 (h in G), <f J g>=0 (f in X), <om g>=<t om g>=0, alternatives (I)/(II) and (I')/(II').
No auxiliary polynomials are added.
usage: python cut_ideals.py mono | python cut_ideals.py write DIR CHAR
"""
import sys, os, itertools
from sympy import symbols, Poly, Rational, expand, Matrix, together, fraction, ilcm, integrate
t,c,a,d,e,z,y=symbols('t c a d e z y')
x0,x1,x2,y0,y1,y2=symbols('x0 x1 x2 y0 y1 y2')
def ip(f):                       # <f> = int_0^1 f dt, coefficientwise
    P=Poly(expand(f),t); return expand(sum(co*Rational(1,k+1) for (k,),co in P.terms()))
def J(f):
    P=Poly(expand(f),t); return expand(sum(co*Rational(1,k+1)*t**(k+1) for (k,),co in P.terms()))
s=1-t
def phi(v,p): return v**2*(v-p)**2
def psi(v,p,q): return v*(v-p)*(2*v-p)*(v-q)
def space(i,v,p,q):
    return {1:[phi(v,p),psi(v,p,q)],2:[v**3,v**4],3:[v**2,v**3],4:[v**2,v**3,v**4],5:[v,v**2,v**3]}[i]
def alt(w,kind,v,p,q):           # w = weight, v = own variable (t for the row, s for the column), p=(c or d), q=(a or e)
    if kind=='I': return [ip((v-q)*(v-p)*v**k*w) for k in (1,2,3)]
    if kind=='II': return [ip(w*phi(v,p)),ip(w*v*phi(v,p))]
    return []
def system(Gi,Xi,kG,kX,bil=True):
    G=space(Gi,t,c,a); X=space(Xi,s,d,e)
    xs=[x0,x1,x2][:len(X)]; ys=[y0,y1,y2][:len(G)]
    om=sum(u*f for u,f in zip(xs,X)); g=sum(u*f for u,f in zip(ys,G))
    eo=[ip(om*J(h)) for h in G]+alt(om,kG,t,c,a)
    eg=[ip(f*J(g)) for f in X]+alt(g,kX,s,d,e)
    eb=[ip(om*g),ip(t*om*g)]
    return xs,ys,eo,eg,eb
def clear(f):
    n,dn=fraction(together(f)); assert not dn.free_symbols; return expand(n)
def cases():
    for Gi in range(1,6):
        for Xi in range(1,6):
            for kG in (('I','II') if Gi==1 else ('-',)):
                for kX in (('I','II') if Xi==1 else ('-',)): yield Gi,Xi,kG,kX
if __name__=='__main__':
    if sys.argv[1]=='mono':
        n=0
        for Gi in range(2,6):
            for Xi in range(2,6):
                M=Matrix([[ip(f*J(h)) for h in space(Gi,t,c,a)] for f in space(Xi,s,d,e)])
                r=M.rank(); ok=r==min(M.shape); n+=1; print('G%d X%d'%(Gi,Xi),M.shape,'rank',r,'OK' if ok else 'FAIL'); assert ok
        print(n,'monomial pairs done')
    else:
        out,ch=sys.argv[2],sys.argv[3]; os.makedirs(out,exist_ok=True); n=0
        for Gi,Xi,kG,kX in cases():
            if Gi>1 and Xi>1: continue
            xs,ys,eo,eg,eb=system(Gi,Xi,kG,kX)
            for i in range(len(xs)):
                for j in range(len(ys)):
                    # chart: first nonzero coordinate is number i (resp. j), normalized to 1; these charts partition the nonzero vectors
                    sub={xs[k]:0 for k in range(i)}; sub[xs[i]]=1; sub.update({ys[k]:0 for k in range(j)}); sub[ys[j]]=1
                    eqs=[clear(f.subs(sub)) for f in eo+eg+eb]; eqs=[f for f in eqs if f!=0]
                    inv=1
                    if Gi==1: inv*=c
                    if Xi==1: inv*=d
                    eqs.append(expand(z*inv-1))
                    vs=sorted(set().union(*[f.free_symbols for f in eqs]),key=str)
                    nm='G%d_X%d_%s_%s_%d%d'%(Gi,Xi,kG.replace('-','n'),kX.replace('-','n'),i,j)
                    with open(f'{out}/{nm}.sing','w') as F:
                        F.write(f'ring r={ch},({",".join(map(str,vs))}),dp;\noption(redSB);\nideal I=\n'+',\n'.join(str(f).replace('**','^') for f in eqs)+f';\nif (size(I)<>{len(eqs)}) {{ ERROR("generators lost"); }}\nideal H=std(I);\nif (reduce(poly(1),H)==0) {{ print("{nm} UNIT"); }} else {{ print("{nm} NOTUNIT dim "+string(dim(H))+" mult "+string(mult(H))); }}\nquit;\n')
                    n+=1
        print(n,'files')
