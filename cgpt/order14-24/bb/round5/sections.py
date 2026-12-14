"""Certify an entire ordinary II-beta section k=2X+w, including the other pivots."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import round4_line as base
from round4_line import (a,b,pol,sp,at_a,value,polynomial,linear_places,
    factor_a,fibre_gcd,small_place,test_scale)

def run(w):
    base.line=lambda v:pol(str(v.rem(a-2*b-w)).replace('b','a'))
    e,proj,opening,pivots=base.setup()
    R=e.op(b'r',proj);assert R
    for L,exp in factor_a(R):
        if not opening.rem(L):continue
        deg=L.deg()[0]
        if deg==612:
            ok=False
            for prime in sp.primerange(1009,2000):
                p=int(prime)
                for x in linear_places(L,p):
                    F,G=[polynomial(at_a(v,x,p),p) for v in (e,proj)]
                    if F.degree()!=3:continue
                    gd=F.gcd(G)
                    if gd.degree()!=1:continue
                    d=-int(gd.monic().nth(0))%p
                    pars,n,P,Q,_,guard=pivots[0]
                    if not value(guard,x,d,p):continue
                    ans=test_scale(p,x,d,n,P,Q,pars,node_value=d)
                    if ans and ans[0].startswith('trace nonzero'):
                        print('[X] section',w,'degree 612 at',p,x,d,ans,flush=True);ok=True;break
                if ok:break
            assert ok
        else:
            for i,(pars,n,P,Q,parts,guard) in enumerate(pivots):
                g=e.rem(L)
                for old in pivots[:i]:
                    g=fibre_gcd(L,g,(old[0][-1]*old[4][0]).rem(L))
                if g.deg()[1]<=0:continue
                guards=[fibre_gcd(L,g,v.rem(L)) for v in parts]
                rows=[[v.rem(L) for v in row] for row in (P,Q)]
                for row in rows:
                    while row and not row[-1]:row.pop()
                print('[X] section',w,'base degree',deg,'pivot',i,small_place(L,g,guards,rows),flush=True)
    print('[P,X] full ordinary II-beta section excluded, intercept',w)
if __name__=='__main__':run(int(sys.argv[1]))
