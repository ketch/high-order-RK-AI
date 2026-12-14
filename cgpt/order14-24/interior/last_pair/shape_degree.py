"""The true hyperplane degree of the map from the regular opening curve to its quintic."""
from pathlib import Path
import json,sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(base/'end_checks'),str(base.parent)]
from algebra import pol, factor_a

def run():
    r=json.loads((base/'end_checks/remaining.json').read_text())['regular']
    C=pol(r['curve']); f=list(map(pol,r['shape']))
    # Exact specialization at 117 distinct integers of a polynomial of z-degree <=116.
    # Work with the fixed x degree 8; handle any degree drop by its Sylvester factor.
    # All samples used here have the full degree, checked individually.
    content=None;maxdeg=-1
    for z in range(2,119):
        t=sum((u*z**i for i,u in enumerate(f)),pol(0))
        assert t.deg()[1]==8
        R=C.op(b'r',t)
        maxdeg=max(maxdeg,R.deg()[0])
        content=R if content is None else content.gcd(R)
    assert maxdeg==711 and content.deg()[0]==588
    print('[X] regular map to quintics: 117 exact norms, maximum k degree 711, content degree 588, moving degree 123')
    print('[X] fixed factors by base degree and multiplicity',[(v.deg()[0],e) for v,e in factor_a(content)])
if __name__=='__main__':run()
