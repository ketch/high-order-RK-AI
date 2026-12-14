"""Local degree charges at unramified rational places of the regular curve."""
from flags import initial
from algebra import pol,Poly,pointer
from ctypes import c_long,CDLL
from fractions import Fraction
from functools import cache
from pathlib import Path
import sympy as sp
import os,sys
from universal import out as reduced
from discriminant_weights import weight
a,b=pol('a'),pol('b')
var=sp.Symbol('a')
lib=CDLL(os.environ['LOCAL_JETS']);lib.start()
def native(name,args,ret=pointer):
    f=getattr(lib,name);f.argtypes=args;f.restype=ret
    return f
compose=native('composition',[pointer]*3)
vord=native('u_order',[pointer],c_long)
reverse=native('reverse_variable',[pointer,c_long,c_long])
jet=native('branch_jet',[pointer,pointer,c_long])
at=native('series_value',[pointer,pointer,c_long])
def subst(f,u,v):return Poly(compose(f.p,u.p,v.p))
def rev(f,j,de):return Poly(reverse(f.p,j,de))
def order(f):return vord(f.p)
def rational_roots(f):
    expr=sp.Poly(str(f.rem(a)).replace('^','**'),sp.Symbol('b'),domain=sp.QQ)
    return [(Fraction(v),m) for v,m in expr.ground_roots().items()]
def vals(f):
    P=sp.Poly(str(f).replace('^','**'),var,domain=sp.QQ)
    return [Fraction(v) for v in reversed(P.all_coeffs())]
@cache
def mask_cost(mask):return weight([(mask>>i)&1 for i in range(5)]) if mask&17 else 0
def flags(ws):
    return sum(mask_cost(sum(1<<i for i,w in enumerate(ws) if w>=l)) for l in range(1,max(ws)+1))
# Integer coefficients accelerate the exact series evaluation. A uniform scalar is harmless.
common=sp.ilcm(*(v.denominator for v in reduced.values()))
mon=[(e,int(v*common)) for e,v in reduced.items()]
from ctypes import c_char_p,POINTER
load=native('set_terms',[c_char_p],None)
load((str(len(mon))+'\n'+''.join(' '.join(map(str,[*e,co]))+'\n' for e,co in mon)).encode())
weighted=native('weighted_order',[POINTER(pointer),POINTER(c_long),pointer,c_long],c_long)
def local_cost(units,ws,L,prec):
    return weighted((pointer*5)(*(v.p for v in units)),(c_long*5)(*ws),L.p,prec)
def side(C,F,path,output,depth=0,infinite_only=False,extensions=False):
    u,v=a,b
    C=C/a**order(C)
    common=min(order(f) for f in F)
    if common:F=[f/a**common for f in F]
    roots=rational_roots(C)
    if extensions and not infinite_only:
        from algebraic_jets import side as field_side, Fibre, ev, partial
        from algebra import factor_a
        # On a nonlinear tangent exchange the two coordinates. The new base
        # polynomial is the exact residue field; the old parameter is zero.
        v0=subst(C.rem(a),b,a)
        for L,e in factor_a(v0):
            if not 2<=L.deg()[0]<=(8 if e==1 else 5):continue
            f0=[subst(z.rem(a),b,a).rem(L) for z in F]
            if (f0[0] and f0[-1] and not local_cost(f0,[0]*5,L,1)):continue
            swap=lambda z:subst(z,b,a)
            translated=swap(C)
            # If the chosen projection ramifies at a smooth point, a second
            # linear coordinate makes its fibre simple at the same centre.
            if e==1 and not ev(Poly(partial(translated.p,1)),pol(0),L):
                swap=lambda z:subst(z,b,a-b)
                translated=swap(C)
                assert ev(Poly(partial(translated.p,1)),pol(0),L)
            amount=field_side(translated,list(map(swap,F)),L,Fibre(L),list(path)+['algebraic centre'],selected=pol(0))
            output.append(amount)
    for y,m in roots:
        if infinite_only and y!=0:continue
        name=path+(str(y),)
        if m>1:
            if depth<8:
                change=lambda z:subst(z,u,pol(y)+u*v)
                side(change(C),list(map(change,F)),name,output,depth+1,extensions=extensions)
                # Only the missing vertical tangent belongs to this other chart.
                if extensions:
                    change=lambda z:subst(z,u*v,pol(y)+u)
                    side(change(C),list(map(change,F)),name+['vertical'] if isinstance(name,list) else name+('vertical',),output,depth+1,True,extensions)
            continue
        # The simple derivative is the only series inverse.
        for length in (9,18,32,48):
            yjet=Poly(jet(C.p,pol(y).p,length))
            rows=[Poly(at(z.p,yjet.p,length)) for z in F]
            if not all(rows):continue
            w0=[order(v) for v in rows]
            if length-max(w0)<2:continue
            w=[t-min(w0) for t in w0]
            prec=min(24,length-max(w0))
            units=[v/a**z for v,z in zip(rows,w0)]
            floor=min(sum(i*j for i,j in zip(e,w)) for e,co in mon)
            new=local_cost(units,w,a,prec)
            if new<floor+prec or prec>=24:break
        else:continue
        if os.environ.get('NORMAL_ORDERS')=='1':
            from normal_order import order as normal_bound
            new=max(new,normal_bound(units,w,a,prec))
        old=flags(w)
        assert new>=old
        if new>old:
            output.append(new-old)
            print('[X] place',','.join(name),'shape orders',w,'old',old,'local at least',new,'extra',new-old,flush=True)
def run(k,extensions=False):
    C,F=initial()
    if k=='inf':
        C=rev(C,0,C.deg()[0]);M=max(f.deg()[0] for f in F);F=[rev(f,0,M) for f in F]
    else:
        k=Fraction(k)
        C=subst(C,a+pol(k),b);F=[subst(f,a+pol(k),b) for f in F]
    extra=[]
    side(C,F,(str(k),'finite'),extra,extensions=extensions)
    C=rev(C,1,C.deg()[1]);M=max(f.deg()[1] for f in F);F=[rev(f,1,M) for f in F]
    side(C,F,(str(k),'infinity'),extra,infinite_only=True,extensions=extensions)
    print('[X] rational opening base',str(k),'additional boundary degree',sum(extra),flush=True)
if __name__=='__main__':run(sys.argv[1],len(sys.argv)>2)
