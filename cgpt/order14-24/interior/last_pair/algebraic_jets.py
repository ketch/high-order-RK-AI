"""Exact valuation gains on finite algebraic opening fibres."""
from rational_jets import *
from algebraic import Fibre
from algebra import factor_a,fibre_gcd
from functools import reduce
evmod=native('modular_value',[pointer]*3)
lift=native('modular_branch',[pointer]*3+[c_long])
partial=native('partial_derivative',[pointer,c_long])
def ev(v,y,L):return Poly(evmod(v.p,y.p,L.p))
def valuation(v,L):
    if not v:raise ValueError('zero, hence only a lower bound')
    i=0
    while not v.rem(L):v=v/L;i+=1
    return i,v
def centre_factors(C,L,F,opening):
    poly=C.rem(L)
    for z in opening:
        if not z.rem(L):continue
        poly=fibre_gcd(L,poly,z)
        if poly.deg()[1]<=0:return []
    raw=F.get(poly)
    if raw.degree()==1:return [raw.monic()]
    return [g.monic() for g,_ in raw.factor_list()[1]]

def translated_centre(C,fs,L,F,G,name,depth):
    # A linear shear separates the conjugate residue points. The new base
    # polynomial must attain their exact number and be irreducible.
    form=F.unpack(G)
    for delta in range(1,5):
        change=lambda z:subst(z,b,(a-b)*Fraction(1,delta))
        A=change(L);B=change(form)
        norm=A.op(b'r',B)
        layers=factor_a(norm)
        if len(layers)!=1:continue
        Q,m=layers[0]
        if m!=1 or Q.deg()[0]!=L.deg()[0]*G.degree():continue
        joint=fibre_gcd(Q,A,B);assert joint.deg()[1]==1
        Fnew=Fibre(Q)
        root=b-Fnew.unpack(Fnew.get(joint).monic())
        return side(change(C),list(map(change,fs)),Q,Fnew,name+['field shear'],depth,selected=root,rich=False)
    raise ArithmeticError('primitive centre projection')

def side(C,fs,L,F,name,depth=0,infinite=False,selected=None,rich=False,skip_root=None):
    _,C=valuation(C,L)
    extra=0
    if selected is not None:candidates=[selected]
    elif infinite:candidates=[pol(0)]
    else:
        opening=([fs[0]*fs[-1]] if not depth else [])
        pieces=centre_factors(C,L,F,opening);candidates=[]
        for G in pieces:
            if G.degree()==1:candidates.append(b-F.unpack(G))
            elif rich and G.degree()*L.deg()[0]<=10:
                extra+=translated_centre(C,fs,L,F,G,name,depth)
    for root in candidates:
        if skip_root is not None and not (root-skip_root).rem(L):continue
        if ev(C,root,L):continue
        # The Taylor coefficient of the new variable after this blowup detects
        # whether the strict transform is simple in its fibre.
        simple=bool(ev(Poly(partial(C.p,1)),root,L))
        if not simple:
            if depth<5:
                change=lambda v:subst(v,a,root+L*b)
                newC=change(C)
                mult,newStrict=valuation(newC,L)
                extra+=side(newStrict,list(map(change,fs)),L,F,name+['tangent'],depth+1,rich=rich)
                if rich and newStrict.rem(L).deg()[1]<mult:
                    first=a-L*b
                    second=subst(root,first,b)+L*b
                    turn=lambda z:subst(z,first,second)
                    uniform=sp.Poly(str(L).replace('^','**'),var).diff()
                    der=F.get(pol(str(uniform.as_expr()).replace('**','^'))).LC
                    direction=F.unpack(F.ring.ground_new(F.field.one/der))
                    extra+=side(turn(C),list(map(turn,fs)),L,F,name+['vertical'],depth+1,selected=direction,rich=False)
            continue
        for precision in (8,15,24):
            y=Poly(lift(C.p,root.p,L.p,precision))
            mod=L**precision
            row=[ev(f,y,mod) for f in fs]
            if not all(row):continue
            parts=[valuation(v,L) for v in row];ws=[z for z,_ in parts]
            prec=min(12,precision-max(ws))
            if prec<2:continue
            w=[i-min(ws) for i in ws]
            cost=local_cost([v for i,v in parts],w,L,prec)
            floor=min(sum(i*j for i,j in zip(e,w)) for e,co in mon)
            if cost<floor+prec or prec>=12:break
        else:continue
        if os.environ.get('NORMAL_ORDERS')=='1':
            from normal_order import order as normal_bound
            cost=max(cost,normal_bound([v for i,v in parts],w,L,prec))
        gain=cost-flags(w);assert gain>=0
        if gain:
            extra+=gain*L.deg()[0]
            print('[X] branch',name,'root',str(root)[:100],'weights',w,'new order at least',cost,'gain over all conjugates',gain*L.deg()[0],flush=True)
    return extra
def bases():
    C,f=initial()
    Ls={str(y):y for i in (0,-1) for y,e in factor_a(C.op(b'r',f[i]))}
    return sorted([y for y in Ls.values() if y.deg()[0]>1],key=lambda L:(L.deg()[0],str(L)))
def run(ix,rich=False):
    L=bases()[ix];F=Fibre(L);C,fs=initial()
    n=side(C,fs,L,F,['finite'],rich=rich,skip_root=(a if ix==1 else None))
    M=max(f.deg()[1] for f in fs)
    n+=side(rev(C,1,C.deg()[1]),[rev(f,1,M) for f in fs],L,F,['infinity'],infinite=True,rich=rich)
    print('[X] algebraic opening base',ix,'degree',L.deg()[0],'additional boundary degree',n,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),len(sys.argv)>2)
