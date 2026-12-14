from late_pivots import determinant_data
from ordinary_rank import interpolate,matrix
from round3_components import total
from algebra import cof,grid_norm
from shape import a,b,pol
from round4_degrees import inverse_pairing
import sys
E,_,_,n,opening=determinant_data()
n=[v/(a*(a-1)) for v in n]
co=[[v/(a**8*(a-1)**3*b**5) for v in
     interpolate(lambda d:cof(matrix(d)[1:])[j],3)] for j in range(4)]
t,s,be,u=co
if __name__=='__main__':
    from export import emit
    delta,=[v for v in opening.factors() if total(v)==3]
    def one(poly,deg):
        v,=[f for f in poly.factors() if total(f)==deg]
        return v
    Tu=grid_norm(E,t)
    boundaries=[a,b,delta,one(E[0],11),one(Tu,22),one(Tu,25),one(n[-1],3)]
    for name,group in [('E',E),('t',t),('s',s),('beta',be),('u',u),('moments',n),('guards',boundaries)]:
        print(name,[z.deg() for z in group],file=sys.stderr)
        for z in group:emit(z)
    for v in inverse_pairing():print(int(v.p),int(v.q))
