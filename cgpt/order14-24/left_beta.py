"""At valuation two, recover the partner by cofactors and test the left F4 row."""
import sympy as S
import itertools as it
from endpoint_opening import b,k,coefficients,middle_row,curve
from beta_norm import equations,call

def partner():
    M=S.Matrix([middle_row(coefficients(2),a,d) for a,d in ((0,1),(1,1),(0,2),(1,2))])
    v=[(-1)**j*M[:,[i for i in range(5) if i!=j]].to_DM().det().as_expr() for j in range(5)]
    g=S.gcd_list(v)
    u=[S.cancel(z/g) for z in v]
    den=S.ilcm(*(S.Poly(z,b,k).clear_denoms()[0] for z in u))
    u=[S.expand(z*den) for z in u]
    P=curve(2)
    loc=S.factor(S.gcd_list([S.resultant(P,z,k) for z in u]))
    print('[X] valuation two cofactor chart, possible base values',loc,flush=True)
    return [0]+u,[H for H,e in S.factor_list(loc)[1] if S.degree(H,b)>1]
def candidates():
    u,extra=partner()
    E=equations(2,u)
    counts,g,d=call(curve(2),E[0],E[1],extra,small=True)
    factors=[h for h,e in S.factor_list(g.as_expr())[1]]
    print('[X] left II-beta F4, additional shape-factor degrees',[S.degree(q,b) for q in factors],flush=True)
    return list(dict.fromkeys(extra+factors+[b-(i-5) for i,e in enumerate(counts[:19]) if e]))
if __name__=='__main__':candidates()
