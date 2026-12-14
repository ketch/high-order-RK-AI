"""Irreducible factors of a b-resultant by primitive pseudo-division."""
from algebra import project_remainder,factor_a
def norm_factors(P,Q):
    if P.deg()[1]<Q.deg()[1]:P,Q=Q,P
    terms={}
    def acc(v,e):
        if not e or v.deg()[0]<=0:return
        for h,k in factor_a(v):
            group=terms.setdefault(h.deg()[0],[])
            for i,(f,old) in enumerate(group):
                if not (f-h):
                    group[i]=(f,old+e*k)
                    break
            else:group.append((h,k*e))
    while Q.deg()[1]>0:
        m,n=P.deg()[1],Q.deg()[1]
        R,U,lc,e=project_remainder(P,Q,steps=True)
        assert R and U, 'common b-component'
        r=R.deg()[1]
        acc(U,n);acc(lc,m-r-e*n)
        P,Q=Q,R
    acc(Q,P.deg()[1])
    vals=[(h,e) for group in terms.values() for h,e in group if e]
    assert all(e>0 for h,e in vals)
    return vals
