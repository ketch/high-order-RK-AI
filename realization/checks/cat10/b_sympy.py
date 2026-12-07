"""Second computer algebra system for (b): G1 x X2..X5, Groebner bases over QQ in sympy (the reflected cases are the same computation)."""
from cut_ideals import *
from sympy import groebner, QQ
n=0
for Xi in (2,3,4,5):
    for kG in ('I','II'):
        xs,ys,eo,eg,eb=system(1,Xi,kG,'-')
        for i in range(len(xs)):
            for j in range(2):
                sub={xs[k]:0 for k in range(i)}; sub[xs[i]]=1; sub.update({ys[k]:0 for k in range(j)}); sub[ys[j]]=1
                eq=[clear(f.subs(sub)) for f in eo+eg+eb]; eq=[f for f in eq if f!=0]+[z*c-1]
                vs=sorted(set().union(*[f.free_symbols for f in eq]),key=str,reverse=True)
                G=groebner(eq,*vs,order='grevlex',domain=QQ); assert G.exprs==[1],(Xi,kG,i,j); n+=1
print(n,'ideals, all equal to (1) over QQ')
