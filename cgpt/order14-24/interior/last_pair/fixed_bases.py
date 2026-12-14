"""Check every finite opening above the base projections of the two outer coefficients."""
from shape_degree import base,json
from algebra import pol,factor_a,fibre_gcd,linear_places,at_a
from algebraic import Fibre
from rational import polynomial
import sympy as sp
from pathlib import Path
import sys
def bases(C,f):
    all_factors={str(h):h for v in (f[0],f[-1]) for h,m in factor_a(C.op(b'r',v))}
    return sorted(all_factors.values(),key=lambda v:(v.deg()[0],str(v)))
def check(ix,normal):
    data=json.loads((base/'end_checks/remaining.json').read_text())['regular']
    f=list(map(pol,data['shape']));C=pol(data['curve']);guards=list(map(pol,data['nonzero']))
    fields=bases(C,f)
    assert list(map(str,fields))==json.loads((base/'last_pair/boundary-bases.json').read_text())['factors']
    L=fields[ix]
    print('[X] fixed base',ix,L.deg()[0],str(L)[:64],flush=True)
    if any(not g.rem(L) for g in guards):return 'whole fibre forbidden'
    from algebra import pointer
    from ctypes import CDLL,c_long,POINTER
    import os
    lib=CDLL(os.environ['LOCAL_JETS']);lib.start()
    native=lib.scale_disc_slice;native.argtypes=[POINTER(pointer),c_long,c_long,POINTER(c_long)];native.restype=None
    co=list(map(pol,Path(normal).read_text().splitlines()[1:]))
    F=Fibre(L);W=C.rem(L)
    for prime in sp.primerange(1009,1800):
        for k in linear_places(L,prime):
            raw=(c_long*481)()
            native((pointer*7)(*(v.p for v in co)),k,prime,raw)
            dis=polynomial(raw,prime)
            witness=lambda f:polynomial(at_a(f,k,prime),prime)
            try:
                if witness(W).degree()!=W.deg()[1]:continue
                candidates=witness(W).gcd(dis)
                # Remove a factor from W only after exact division at the
                # opening base. The residue selects which guards to try.
                for g in [*guards,None]:
                    if candidates.degree()==0:break
                    if g is None:
                        pieces=co
                        if any(not candidates.gcd(witness(t)).degree() for t in co):continue
                    else:
                        pieces=[g]
                        if not candidates.gcd(witness(g)).degree():continue
                    while W.deg()[1]>0:
                        exact=W
                        for t in pieces:
                            exact=fibre_gcd(L,exact,t)
                            if exact.deg()[1]<=0:break
                        if exact.deg()[1]<=0:break
                        left=F.get(W).exquo(F.get(exact))
                        W=F.unpack(left)
                    if witness(W).degree()!=W.deg()[1]:break
                    candidates=witness(W).gcd(dis)
                if witness(W).degree()==W.deg()[1] and witness(W).gcd(dis).degree()==0:
                    control=witness(W).sqf_part()
                    for g in guards:
                        control=control.exquo(control.gcd(witness(g)))
                    rank=control
                    for g in co:rank=rank.gcd(witness(g))
                    control=control.exquo(rank)
                    if control.degree()<=0:continue
                    print('[X] full surviving shape degree',W.deg()[1],'homogeneous discriminant gcd one at',prime,k,
                          '; deleting the discriminant leaves',control.degree(),'distinct guarded rank-six shapes at this place',flush=True)
                    return 'excluded by exact guard divisions and unit resultant'
            except ArithmeticError:continue
    raise ArithmeticError('residual shape has a repeated scale')
if __name__=='__main__':
    print('[X] fixed base exclusion:',check(int(sys.argv[1]),sys.argv[2]))
