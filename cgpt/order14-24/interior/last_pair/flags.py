"""Degrees of coordinate projections and the contribution at the shape boundary."""
from normal import base,pol,json
from ctypes import CDLL,c_long
from algebra import pointer
from itertools import combinations
from pathlib import Path
import os,sys

def initial():
    data=json.loads((base/'end_checks/remaining.json').read_text())['regular']
    return pol(data['curve']),list(map(pol,data['shape']))

def compute(S):
    C,v=initial();forms=[v[int(i)-1] for i in S]
    def hyper(z):return sum((f*z**i for i,f in enumerate(forms)),pol(0))
    first,second=[C.op(b'r',hyper(z)) for z in (2,3)]
    G=first.gcd(second)
    d=max(first.deg()[0],second.deg()[0])-G.deg()[0]
    maxx=max(z.deg()[1] for z in forms)
    assert all(hyper(z).deg()[1]==maxx for z in (2,3))
    # Equate the coefficients of the norm of this rational normal curve of
    # hyperplanes. At an individual place the indeterminate z distinguishes
    # the leading coefficients of all nonzero coordinate functions.
    lib=CDLL(os.environ['FLAG_DEGREES']);lib.start()
    cert=lib.verify_shape_degree;cert.argtypes=[pointer,pointer,pointer,c_long];cert.restype=c_long
    last=C.deg()[1]*(len(S)-1)+2
    for z in range(4,last+1):
        h=hyper(z)
        assert h.deg()[1]==maxx
        assert cert(C.p,h.p,G.p,d)<=d
    print('[X] coordinates',S,'moving degree',d,'fixed content degree',G.deg()[0], 'rational sections',last-1,flush=True)
    return d

def finish(manifest):
    from discriminant_weights import weight
    rows=Path(manifest).read_text().splitlines()
    degrees={r.split()[2]:int(r.split()[5]) for r in rows if r.startswith('[X] coordinates ')}
    assert len(degrees)==26
    allset=frozenset(range(1,6));mass={};total=0
    assert degrees['12345']==123
    for size in range(5,0,-1):
        for seq in combinations(allset,size):
            S=frozenset(seq);key=''.join(map(str,seq))
            d=degrees[key] if size>=2 else 0
            T=123-d-sum(mu for K,mu in mass.items() if K>S)
            assert T>=0
            mass[S]=T
            cost=weight([int(i in S) for i in range(1,6)]) if (1 in S or 5 in S) else 0
            assert cost>=0
            if T and cost:print('[X] boundary flag',key,'thickness',T,'discriminant order at least',cost)
            total+=T*cost
    assert total==2066
    print('[P,X] moving-degree budget 5535 minus boundary',total,'minus rank drop 480 minus failed simple triples 1728 equals',5535-total-480-1728)
if __name__=='__main__':
    if sys.argv[1]=='total':finish(sys.argv[2])
    else:compute(sys.argv[1])
